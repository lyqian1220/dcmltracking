import numpy as np
import matplotlib.pyplot as plt
import os
import pickle

from src.match.matcher import Match
from src.match import metrics
from src.performance.initializer import cache_results, load_evt


def get_hit_data(mc_dict, good_track_dict, mdc_track_dict):
    
    pt_values = []
    cos_values = []
    phi_values = []
    eff_values = []
    purity_values = []
    print("Extracting get hit data...")
    for i, (evt_good_dict, evt_mdc_dict, evt_mc_dict) in enumerate(zip(good_track_dict, mdc_track_dict, mc_dict)):
        print(f"Processing event {i}...")
        if not evt_good_dict:
            continue  # 跳过空事件
        
        for trkid, track in evt_good_dict.items():
            rec_dict = track.get('Rec', {})
            # print("rec_dict:", rec_dict)
            mc_idx = next(iter(rec_dict.keys()))
            mdc_q = evt_mdc_dict[trkid]["Mdc"]["charge"]
            if mc_idx not in evt_mc_dict:
                continue
            mc_q = evt_mc_dict[mc_idx]["Mc"]["charge"]
            if mdc_q != mc_q:
                continue
            purity = rec_dict[mc_idx]["purity"]
            
            pt_values.append(evt_mc_dict[mc_idx]["Mc"]["pT"])
            cos_values.append(evt_mc_dict[mc_idx]["Mc"]["cos"])
            phi_values.append(evt_mc_dict[mc_idx]["Mc"]["phi"])
            eff_values.append(rec_dict[mc_idx]["eff"])
            purity_values.append(rec_dict[mc_idx]["purity"])

    return pt_values, cos_values, phi_values, eff_values, purity_values

def get_hit_violin_data(
    common_mc_info_dict, 
    good_track_dict_trad, good_track_dict_ml, 
    mdc_track_dict_trad, mdc_track_dict_ml,
    ):

    pt_values_trad, cos_values_trad, phi_values_trad, eff_values_trad, purity_values_trad = get_hit_data(
        mc_dict=common_mc_info_dict,
        good_track_dict=good_track_dict_trad,
        mdc_track_dict=mdc_track_dict_trad,
    )

    pt_values_ml, cos_values_ml, phi_values_ml, eff_values_ml, purity_values_ml = get_hit_data(
        mc_dict=common_mc_info_dict,
        good_track_dict=good_track_dict_ml,
        mdc_track_dict=mdc_track_dict_ml,
    )

    hit_violin_data = {'eff_pt': [], 'eff_cos': [], 'purity_pt': [], 'purity_cos': [], 'eff_phi': [], 'purity_phi': []}
    hit_violin_labels = {'trad': "BOSS Finder", 'ml': "GNN Finder"}
    # hit_violin_colors = {'trad': "#1f77b4", 'ml': "#ff7f0e"}
    # hit_violin_colors = {'trad': (45/255, 64/255, 105/255), 'ml': (225/255, 128/255, 96/255)}
    hit_violin_colors = {'trad': '#2d4069', 'ml': '#e18060'}
    hit_violin_configs = [
        ('eff_pt', 'trad', eff_values_trad, pt_values_trad),
        ('eff_pt', 'ml', eff_values_ml, pt_values_ml),
        ('eff_cos', 'trad', eff_values_trad, cos_values_trad),
        ('eff_cos', 'ml', eff_values_ml, cos_values_ml),
        ('eff_phi', 'trad', eff_values_trad, phi_values_trad),
        ('eff_phi', 'ml', eff_values_ml, phi_values_ml),
        ('purity_pt', 'trad', purity_values_trad, pt_values_trad),
        ('purity_pt', 'ml', purity_values_ml, pt_values_ml),
        ('purity_cos', 'trad', purity_values_trad, cos_values_trad),
        ('purity_cos', 'ml', purity_values_ml, cos_values_ml),
        ('purity_phi', 'trad', purity_values_trad, phi_values_trad),
        ('purity_phi', 'ml', purity_values_ml, phi_values_ml)
    ]

    for metric_key, data_type, values, bin_values in hit_violin_configs:
        label = hit_violin_labels[data_type]
        color = hit_violin_colors[data_type]
        hit_violin_data[metric_key].append((label, values, bin_values, color))

    return hit_violin_data

def plot_violin(data, bins, xlabel, ylabel, ylim, yticks, data_type):
    fig, ax = plt.subplots(1, 1, figsize=(6, 4))
    n_bins = len(bins) - 1
    bin_centers = (bins[:-1] + bins[1:]) / 2  # 自动计算中心值（确保为目标值）
    # 调整小提琴图位置（与中心值对齐）
    positions = bin_centers
    
    handles = []
    for j, (label, values, bin_values, color) in enumerate(data):
        binned_data = []
        for i in range(n_bins):
            # 筛选当前bin的数据
            mask = (np.array(bin_values) >= bins[i]) & (np.array(bin_values) < bins[i+1])
            binned = [values[k] for k, m in enumerate(mask) if m]
            binned_data.append(binned if binned else [np.nan])
        
        parts = ax.violinplot(
            binned_data,
            positions=positions + (-1)**j * 0.001,  # 左右错开
            points=100,
            widths=0.1,
            showmeans=True,
            showextrema=False,
            showmedians=True,
            quantiles=None,
            bw_method=0.5,
            side='high' if j == 0 else 'low'
        )
        
        # 设置颜色并收集图例句柄
        for pc in parts['bodies']:
            pc.set_facecolor(color)
            pc.set_alpha(1)
        
        parts['cmedians'].set_color('gray')    # 深灰色
        parts['cmedians'].set_linestyle('--')      # 虚线
        parts['cmedians'].set_linewidth(1.)

        parts['cmeans'].set_color('gray')          # 平均值线颜色（深灰色）
        parts['cmeans'].set_linestyle('--')        # 平均值线样式（虚线）
        parts['cmeans'].set_linewidth(1.)

        handles.append(parts['bodies'][0])
    
    # 坐标轴设置
    bin_centers = [(bins[i] + bins[i+1])/2 for i in range(n_bins)]
    ax.set_xticks(positions)
    ax.set_xticklabels([f'{c:.2f}' for c in bin_centers])
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_ylim(ylim)
    ax.set_yticks(yticks)

    for boundary in bins:  # 遍历所有边界（不跳过首尾）
        ax.axvline(
            x=boundary,
            color='gray',
            linestyle='--',
            linewidth=1.3,
            alpha=0.3,
            ymin=0.0,  # 线的起始高度（相对y轴范围的5%）
            ymax=5/6   # 线的结束高度（相对y轴范围的95%）
        )
    
    ax.set_facecolor('white')
    ax.legend(handles, [d[0] for d in data], loc='lower right', frameon=True)
    ax.text(0.02, 0.97, r'BESIII $\it{Simulation}$',
            fontsize=10,
            ha='left', va='top',
            transform=ax.transAxes,
            color='black')
    
    ax.text(0.90, 0.97, f'{data_type}',
            fontsize=10,
            ha='right', va='top',
            transform=ax.transAxes,
            color='black')
    
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color('black')
        spine.set_linewidth(1)
    
    plt.tight_layout()
    plt.close()

    return fig
