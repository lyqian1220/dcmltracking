import matplotlib.pyplot as plt
import numpy as np
import os
from scipy.optimize import curve_fit

from src.performance import config
from src.performance.initializer import cache_results
from src.performance import data_loader


# Global cache path (can be overridden by function parameter)
DEFAULT_CACHE_PATH = "./cache"


def gaussian(x, mu, sigma, amplitude):
    """Gaussian function for fitting"""
    return amplitude * np.exp(-(x - mu)**2 / (2 * sigma**2)) / (sigma * np.sqrt(2 * np.pi))

def get_mc_truth_data(mc_dict, param_name):
    param_truth = []
    for evt_mc_dict in mc_dict:
        if not evt_mc_dict:
            continue
        for track_index, track_info in evt_mc_dict.items():
            param_truth.append(track_info["Mc"][param_name])

    param_truth_np = np.array(param_truth)
    return param_truth_np

def match_good_charge_track(evt_label, common_mc_info_dict, track_dict, good_track_dict, track_type, param_name,  cache_path):
    
    param_data = []
    param_diff = []
    for i, (evt_good_dict, evt_type_dict, evt_mc_dict) in enumerate(zip(good_track_dict, track_dict, common_mc_info_dict)):
        # print(f"Processing event {i}...")
        if not evt_good_dict or not evt_mc_dict:
            continue
        
        for trkid, track in evt_good_dict.items():
            track_rec_dict = track.get('Rec', {})
            trackIndex = next(iter(track_rec_dict.keys()))  # 获取唯一trackIndex
            
            # 获取电荷并判断
            type_q = evt_type_dict[trkid][track_type]["charge"]
            if trackIndex not in evt_mc_dict:
                continue
            mc_q = evt_mc_dict[trackIndex]["Mc"]["charge"]
            
            # Kal额外判断status
            if track_type == "Kal":
                status = track.get('status', {})
                if type_q == mc_q and status == 0:
                    param_data.append(evt_type_dict[trkid][track_type][param_name])
                    param_diff.append(evt_type_dict[trkid][track_type][param_name] - evt_mc_dict[trackIndex]["Mc"][param_name])
            else:  # Mdc
                if type_q == mc_q:
                    param_data.append(evt_type_dict[trkid][track_type][param_name])
                    param_diff.append(evt_type_dict[trkid][track_type][param_name] - evt_mc_dict[trackIndex]["Mc"][param_name])
    
    param_data = np.array(param_data)
    param_diff = np.array(param_diff)

    return (param_data, param_diff)

import numpy as np

def match_common_good_charge_track(
    common_mc_info_dict, 
    track_dict_trad,    # 传统方法的track_dict
    track_dict_ml,      # 机器学习方法的track_dict
    good_track_dict_trad,  # 传统方法的good_track_dict
    good_track_dict_ml,    # 机器学习方法的good_track_dict
    track_type, 
    param_name,  
):
    # 存储两种方法共有的trackIndex对应的参数及差异
    trad_param_data = []
    ml_param_data = []
    trad_param_diff = []  # 传统方法参数 - MC参数
    ml_param_diff = []    # 机器学习方法参数 - MC参数


    for i, (evt_good_trad, evt_good_ml, evt_track_trad, evt_track_ml, evt_mc_dict) in enumerate(zip(
        good_track_dict_trad, good_track_dict_ml, track_dict_trad, track_dict_ml, common_mc_info_dict)):
        if not evt_good_trad or not evt_good_ml or not evt_mc_dict:
            continue

        # --------------------------
        # 关键修改：构建「trackIndex → trkid」的映射（两种方法分别构建）
        # 目的：通过trackIndex找到两种方法对应的同一径迹的trkid
        # --------------------------
        # 1. 传统方法：trackIndex → trkid 映射
        trad_trackIndex_to_trkid = {}
        for trkid, good_track in evt_good_trad.items():
            rec_dict = good_track.get('Rec', {})
            trackIndex = next(iter(rec_dict.keys()))  # 每个good轨迹的唯一trackIndex
            trad_trackIndex_to_trkid[trackIndex] = trkid  # 记录映射关系

        ml_trackIndex_to_trkid = {}
        for trkid, good_track in evt_good_ml.items():
            rec_dict = good_track.get('Rec', {})
            trackIndex = next(iter(rec_dict.keys()))  # 每个good轨迹的唯一trackIndex
            ml_trackIndex_to_trkid[trackIndex] = trkid  # 记录映射关系

        # --------------------------
        # 筛选两种方法共有的trackIndex（核心匹配逻辑）
        # --------------------------
        # 提取两种方法中存在的trackIndex，并取交集（确保MC中也存在该trackIndex）
        trad_valid_trackIndices = set(trad_trackIndex_to_trkid.keys()) & set(evt_mc_dict.keys())
        ml_valid_trackIndices = set(ml_trackIndex_to_trkid.keys()) & set(evt_mc_dict.keys())
        common_trackIndices = trad_valid_trackIndices & ml_valid_trackIndices  # 共有的有效trackIndex

        if not common_trackIndices:
            continue  # 无共有trackIndex，跳过当前事件

        # --------------------------
        # 基于共有trackIndex提取参数并验证
        # --------------------------
        for trackIndex in common_trackIndices:
            # 1. 通过trackIndex找到两种方法对应的trkid
            trad_trkid = trad_trackIndex_to_trkid[trackIndex]
            ml_trkid = ml_trackIndex_to_trkid[trackIndex]

            # 2. 确保两种方法的trkid在各自的track_dict中存在（避免键不存在错误）
            if trad_trkid not in evt_track_trad or ml_trkid not in evt_track_ml:
                continue
            if track_type not in evt_track_trad[trad_trkid] or track_type not in evt_track_ml[ml_trkid]:
                continue

            # 3. 电荷验证（两种方法的电荷需与MC一致）
            mc_charge = evt_mc_dict[trackIndex]["Mc"]["charge"]  # MC的电荷
            trad_charge = evt_track_trad[trad_trkid][track_type]["charge"]  # 传统方法的电荷
            ml_charge = evt_track_ml[ml_trkid][track_type]["charge"]      # 机器学习方法的电荷

            # 4. Kal类型额外验证status=0（两种方法都需满足）
            if track_type == "Kal":
                # 提取两种方法的status（从good_track_dict中获取）
                trad_status = evt_good_trad[trad_trkid].get('status', -1)
                ml_status = evt_good_ml[ml_trkid].get('status', -1)
                # 仅保留：电荷一致 + status=0 的径迹
                if (trad_charge != mc_charge) or (ml_charge != mc_charge) or (trad_status != 0) or (ml_status != 0):
                    continue
            else:  # Mdc类型：仅需电荷一致
                if (trad_charge != mc_charge) or (ml_charge != mc_charge):
                    continue

            # 5. 提取参数并计算与MC的差异
            mc_param = evt_mc_dict[trackIndex]["Mc"][param_name]  # MC的目标参数
            # 传统方法的参数及差异
            trad_param = evt_track_trad[trad_trkid][track_type][param_name]
            trad_param_diff.append(trad_param - mc_param)
            trad_param_data.append(trad_param)
            # 机器学习方法的参数及差异
            ml_param = evt_track_ml[ml_trkid][track_type][param_name]
            ml_param_diff.append(ml_param - mc_param)
            ml_param_data.append(ml_param)

    # 转换为numpy数组，便于后续统计/绘图
    return trad_param_data, ml_param_data, trad_param_diff, ml_param_diff

def fit_and_plot_gaussian(ax, data, bins, track_type, linestyle, label_prefix, param_name, is_rk=True):
    # Create histogram
    n, bins, _ = ax.hist(data, bins=bins, color=color, histtype='step', fill=False)
    
    # Initial guess for parameters [mu, sigma, amplitude]
    initial_guess = [np.mean(data), np.std(data), np.max(n) * (bins[1] - bins[0])]
    
    # Calculate bin centers for fitting
    bin_centers = (bins[:-1] + bins[1:]) / 2
    
    # Fit Gaussian using curve_fit
    popt, pcov = curve_fit(gaussian, bin_centers, n, p0=initial_guess)
    mu, sigma, amplitude = popt

    # Calculate standard errors from the covariance matrix
    mu_error, sigma_error = np.sqrt(np.diag(pcov)[:2])  # Extract errors for mu and sigma
    
    # Generate points for the fitted curve
    x = np.linspace(bins[0], bins[-1], 101)
    
    ax.plot(x, gaussian(x, mu, sigma, amplitude), 
            color='red', linestyle=linestyle, lw=2)
    
    # Add fit parameters as text in upper right
    fit_text = f'Entries = {len(data)}\nμ = {mu:.4f} ± {mu_error:.4f}\nσ = {sigma:.4f} ± {sigma_error:.4f}'
    ax.text(0.98, 0.98, fit_text, transform=ax.transAxes, fontsize=15, 
            verticalalignment='top', horizontalalignment='right')

    
    # if label_prefix == "BOSS":
    #     text = f"{track_type}Track:\n{label_prefix}+Kal"
    # elif is_rk:
    #     text = f"{track_type}Track:\n{label_prefix}+Kal+RK"
    # else:
    #     text = f"{track_type}Track:\n{label_prefix}"

    # ax.text(0.02, 0.98, text, transform=ax.transAxes, fontsize=18, 
    #         verticalalignment='top', horizontalalignment='left')

    ax.set_xlabel(f'{param_name}_{label_prefix.lower()} - {param_name}_truth')
    ax.set_ylabel('Counts')
    ax.set_title(f'{param_name} Difference ({label_prefix} - Truth)')
    # ax.legend(loc='upper right', fontsize=15, handlelength=1.0, framealpha=0.0)
    ax.grid(True, alpha=0.3)

def fit_and_plot_gaus_new(ax, data, bins, track_type, linestyle, label, param_name, is_rk=True, color=None, fit_color=None):
    # 创建不填充的step直方图
    n, bins, _ = ax.hist(data, bins=bins, color=color, histtype='step', 
                         linestyle=linestyle, linewidth=2, label=label)
    
    # 初始参数猜测 [mu, sigma, amplitude]
    initial_guess = [np.mean(data), np.std(data), np.max(n) * (bins[1] - bins[0])]
    
    # 计算 bins 中心用于拟合
    bin_centers = (bins[:-1] + bins[1:]) / 2
    
    # 使用 curve_fit 进行高斯拟合
    popt, pcov = curve_fit(gaussian, bin_centers, n, p0=initial_guess)
    mu, sigma, amplitude = popt

    # 从协方差矩阵计算标准误差
    mu_error, sigma_error = np.sqrt(np.diag(pcov)[:2])  # 提取 mu 和 sigma 的误差
    
    # 生成拟合曲线的点
    x = np.linspace(bins[0], bins[-1], 101)
    
    # 绘制拟合曲线，使用指定的拟合颜色
    # ax.plot(x, gaussian(x, mu, sigma, amplitude), 
    #         color=fit_color, linestyle=linestyle, lw=2)
    # ax.legend(loc='upper left', fontsize=12, handlelength=1.0, framealpha=0.0)
    
    # 返回拟合参数，以便在外部统一处理文本
    return {
        'label': label,
        'entries': len(data),
        'mu': mu,
        'mu_error': mu_error,
        'sigma': sigma,
        'sigma_error': sigma_error,
        'color': color
    }

def double_gaussian(x, mu1, sigma1, amp1, mu2, sigma2, amp2):
    """
    双高斯函数模型
    参数:
    - x: 自变量
    - mu1, sigma1, amp1: 第一个高斯的均值、标准差和振幅
    - mu2, sigma2, amp2: 第二个高斯的均值、标准差和振幅
    """
    g1 = amp1 * np.exp(-(x - mu1)**2 / (2 * sigma1**2))
    g2 = amp2 * np.exp(-(x - mu2)**2 / (2 * sigma2**2))
    return g1 + g2



def plot_origin(
    common_mc_info_dict, 
    track_dict_trad, track_dict_ml,
    good_track_dict_trad, good_track_dict_ml,
    track_type, param_name="dr", 
    is_rk=True, cache_path=DEFAULT_CACHE_PATH
    ):
    
    param_truth_cache_key = f"mc_truth_{param_name}_dict"
    param_truth = cache_results(
        get_mc_truth_data,
        mc_dict=common_mc_info_dict, 
        param_name=param_name,
        cache_path=cache_path,
        cache_key=param_truth_cache_key
        )
    

    param_trad, param_ml, param_diff_trad, param_diff_ml = match_common_good_charge_track(
        common_mc_info_dict,
        track_dict_trad,
        track_dict_ml,
        good_track_dict_trad,
        good_track_dict_ml,
        track_type,
        param_name
    )

    # Get configuration for bins
    if is_rk:
        config_data = config.resolution_config(param_name)
    else:
        config_data = config.resolution_config_MDC(param_name)

    param_bins = np.linspace(config_data["range_min"], config_data["range_max"], config_data["num_bins"])
    diff_bins = np.linspace(config_data["diff_range_min"], config_data["diff_range_max"], config_data["diff_num_bins"])

    # Create figure with two subplots (1 row, 2 columns)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))
    
    # First plot: Comparison of parameter distributions
    ax1.hist(param_truth, bins=param_bins, alpha=0.5, label='Truth', color='red', histtype='step')
    ax1.hist(param_trad, bins=param_bins, alpha=0.5, label='BOSS', color='green', histtype='step')
    ax1.hist(param_ml, bins=param_bins, alpha=0.5, label='GNN', color='blue', histtype='step')
    ax1.set_xlabel(config_data["xlabel"])
    ax1.set_ylabel('Counts')
    ax1.set_title(f'{param_name} Distribution')
    ax1.legend(loc='upper right')
    ax1.grid(True, alpha=0.3)
    
    # Second and third plots: Difference distributions with Gaussian fits
    fit_and_plot_gaussian(ax2, param_diff_trad, diff_bins, track_type, '-', 'BOSS', param_name, is_rk)
    fit_and_plot_gaussian(ax2, param_diff_ml, diff_bins, track_type, '-', 'GNN', param_name, is_rk)
    ax2.set_title(f'{param_name} Difference Comparison')
    ax2.legend(loc='upper right')

    # Adjust layout to prevent overlap
    plt.tight_layout()
    
    return fig

def plot(
    common_mc_info_dict, 
    track_dict_trad, track_dict_ml,
    good_track_dict_trad, good_track_dict_ml,
    track_type, param_name="dr", 
    is_rk=True, cache_path=DEFAULT_CACHE_PATH
    ):
    
    param_truth_cache_key = f"mc_truth_{param_name}_dict"
    param_truth = cache_results(
        get_mc_truth_data,
        mc_dict=common_mc_info_dict, 
        param_name=param_name,
        cache_path=cache_path,
        cache_key=param_truth_cache_key
        )
    

    param_trad, param_ml, param_diff_trad, param_diff_ml = match_common_good_charge_track(
        common_mc_info_dict,
        track_dict_trad,
        track_dict_ml,
        good_track_dict_trad,
        good_track_dict_ml,
        track_type,
        param_name
    )

    # 获取 bins 配置
    if is_rk:
        config_data = config.resolution_config(param_name)
    else:
        config_data = config.resolution_config_MDC(param_name)

    param_bins = np.linspace(config_data["range_min"], config_data["range_max"], config_data["num_bins"])
    diff_bins = np.linspace(config_data["diff_range_min"], config_data["diff_range_max"], config_data["diff_num_bins"])

    # 创建包含两个子图的画布（1行2列）
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4))
    # fig.subplot_params(left=0.1, right=0.9, bottom=0.2, top=0.8, wspace=0.3)
    
    # 第一个子图：参数分布对比
    ax1.hist(param_truth, bins=param_bins, alpha=0.5, label='Truth', color='red', histtype='step')
    ax1.hist(param_trad, bins=param_bins, alpha=0.5, label='BOSS', color='green', histtype='step')
    ax1.hist(param_ml, bins=param_bins, alpha=0.5, label='GNN', color='blue', histtype='step')
    ax1.set_xlabel(f'${param_name}\ $' + config_data["xlabel"])
    ax1.set_ylabel('Counts', fontsize=12)
    ax1.set_title(f'{param_name} Distribution', fontsize=12)
    ax1.legend(loc='upper right')
    ax1.grid(True, alpha=0.3)
    
    # 定义两种数据的颜色 - 直方图和拟合曲线使用相同色系但不同色调
    colors = {
        'BOSS': {'hist': (45/255, 64/255, 105/255), 'fit': 'limegreen'},
        'GNN': {'hist': (225/255, 128/255, 96/255), 'fit': 'gray'}
    }
    
    # 绘制两种差异分布及高斯拟合
    boss_fit = fit_and_plot_gaus_new(
        ax2, param_diff_trad, diff_bins, track_type, 
        '-', 'BOSS', param_name, is_rk,
        color=colors['BOSS']['hist'], 
        fit_color=colors['BOSS']['fit']
    )
    
    gnn_fit = fit_and_plot_gaus_new(
        ax2, param_diff_ml, diff_bins, track_type, 
        '-', 'GNN', param_name, is_rk,
        color=colors['GNN']['hist'], 
        fit_color=colors['GNN']['fit']
    )
    
    # 统一处理右上角的文本标注
    # 计算条目总数
    total_entries = boss_fit['entries']
    text_lines = [f'Entries = {total_entries}']
    
    # # 添加BOSS的参数
    # text_lines.append(
    #     f"{boss_fit['label']}: μ = {boss_fit['mu']:.4f} ± {boss_fit['mu_error']:.4f},\n"
    #     f"σ = {boss_fit['sigma']:.4f} ± {boss_fit['sigma_error']:.4f}"
    # )
    
    # # 添加GNN的参数
    # text_lines.append(
    #     f"{gnn_fit['label']}: μ = {gnn_fit['mu']:.4f} ± {gnn_fit['mu_error']:.4f},\n"
    #     f"σ = {gnn_fit['sigma']:.4f} ± {gnn_fit['sigma_error']:.4f}"
    # )
    
    # # 合并文本并添加到图表
    # fit_text = '\n'.join(text_lines)
    # ax2.text(0.02, 0.98, fit_text, transform=ax2.transAxes, fontsize=10, 
    #          verticalalignment='top', horizontalalignment='left',
    #          bbox=dict(facecolor='white', alpha=0.2, boxstyle='round,pad=0.5',
    #          edgecolor='gray'))
    
    # 设置第二个子图的标题和标签
    ax2.set_title(f'{param_name} Difference Comparison', fontsize=15)
    ax2.set_xlabel(f'${param_name}^{{pred}} - {param_name}^{{truth}}\ $' + config_data["xlabel"], fontsize=15)
    ax2.set_ylabel('Counts', fontsize=15)
    ax2.tick_params(axis='x', labelsize=12)
    ax2.tick_params(axis='y', labelsize=12)
    ax2.legend(loc='upper right')
    # ax2.grid(True, alpha=0.3)
    for spine in ax2.spines.values():
        spine.set_linewidth(1.5)
    plt.tight_layout(pad=1)
    
    return fig

