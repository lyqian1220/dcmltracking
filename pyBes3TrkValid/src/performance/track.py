import matplotlib.pyplot as plt
import numpy as np
from tabulate import tabulate

from src.match import metrics
from src.match.matcher import Match
from src.performance.initializer import get_cache_key, cache_results

def extract_common_mc_info(trad_mc_info_dict, ml_mc_info_dict):
    common_mc_info_dict = [] 
    
    for trad_evt, ml_evt in zip(trad_mc_info_dict, ml_mc_info_dict):
        current_common = {}
        
        if not trad_evt or not ml_evt:
            common_mc_info_dict.append(current_common)
            continue
            
        common_track_indices = set(trad_evt.keys()) & set(ml_evt.keys())
        if not common_track_indices:
            common_mc_info_dict.append(current_common)
            continue
        
        for track_idx in common_track_indices:
            current_common[track_idx] = trad_evt[track_idx]
        
        common_mc_info_dict.append(current_common)
    
    return common_mc_info_dict

def compute_efficiency(numerator, denominator):
    
    eff = np.divide(
        numerator, 
        denominator, 
        out=np.zeros_like(numerator, dtype=float), 
        where=denominator != 0
    )
    
    mask = denominator > 0
    err = np.zeros_like(eff)
    err[mask] = np.sqrt(eff[mask] * (1 - eff[mask]) / denominator[mask])
    
    total_num = np.sum(numerator)
    total_den = np.sum(denominator)
    total_eff = total_num / total_den if total_den > 0 else 0.0
    total_err = np.sqrt(total_eff * (1 - total_eff) / total_den) if total_den > 0 else 0.0
    
    return eff, err, total_eff, total_err

def compute_denominator(common_mc_info_dict, x_type, xbins):
    denominator = np.zeros(len(xbins) - 1)
    for evt_common in common_mc_info_dict:
        if not evt_common:
            continue
        
        for track_info in evt_common.values():
            xvar = track_info["Mc"][x_type]
            bin_idx = np.searchsorted(xbins, xvar, side='right') - 1
            if 0 <= bin_idx < len(denominator):
                denominator[bin_idx] += 1
    
    return denominator

def compute_numerator(
    common_mc_info_dict,
    track_type, x_type, 
    track_dict, track_mdc_dict, track_kal_dict, 
    xbins, is_charge=False
    ):
    # print(f"Computing numerator for track_type: {track_type}, x_type: {x_type}, is_charge: {is_charge}")
    finder_numerator = np.zeros(len(xbins) - 1)
    fitter_numerator = np.zeros(len(xbins) - 1)
    if is_charge:
        charge_finder_numerator = np.zeros(len(xbins) - 1)
        charge_fitter_numerator = np.zeros(len(xbins) - 1)
    
    for evt_track_dict, evt_mc_dict, evt_mdc_dict, evt_kal_dict in zip(
        track_dict, common_mc_info_dict, track_mdc_dict, track_kal_dict
    ):  
        if not evt_track_dict:
            continue
        # print("type:", type(evt_track_dict))
        for trkid, track in evt_track_dict.items():
            # print(f"trackID:{trkid}, track:{track}")
            rec_dict = track.get('Rec', {})
            # print(f"rec_dict: {rec_dict}")
            if track_type == "Good" or track_type == "Charge":
                mc_idx = next(iter(rec_dict.keys()))
                # print(f"mc_idx: {mc_idx}")
                if mc_idx not in evt_mc_dict:
                    continue
                xvar = evt_mc_dict[mc_idx]["Mc"][x_type]
                status = track.get('status', {})
            elif track_type == "Fake" or track_type == "Clone":
                if trkid in evt_mdc_dict:
                    xvar = evt_mdc_dict[trkid]["Mdc"][x_type]
                    status = evt_kal_dict[trkid]["Kal"]["status"]

            bin_idx = np.searchsorted(xbins, xvar, side='right') - 1
            if not (0 <= bin_idx < len(finder_numerator)):
                continue
            
            if is_charge:
                # print("debug:", evt_mdc_dict[trkid])
                mdc_q = evt_mdc_dict[trkid]["Mdc"]["charge"]
                kal_q = evt_kal_dict[trkid]["Kal"]["charge"]
                mc_q = evt_mc_dict[mc_idx]["Mc"]["charge"]
                if mdc_q == mc_q:
                    charge_finder_numerator[bin_idx] += 1
                if kal_q == mc_q and status == 0:
                    charge_fitter_numerator[bin_idx] += 1
            else:
                finder_numerator[bin_idx] += 1
                if status == 0:
                    fitter_numerator[bin_idx] += 1

    if is_charge:
        finder_numerator = charge_finder_numerator
        fitter_numerator = charge_fitter_numerator
    
    return finder_numerator, fitter_numerator

def plot_configs_origin(
    ax, data_type, bin_centers, bin_widths, xlabel, ylim,
    eff_trad, err_trad, 
    eff_ml, err_ml,
    eff_fit_trad, err_fit_trad,
    eff_fit_ml, err_fit_ml,
    track_type, is_charge=False,
    ):
    
    
    # Plot traditional method efficiency
    errorbar_container1 = ax.errorbar(bin_centers, eff_trad, yerr=err_trad, xerr=bin_widths,
                                     fmt='-o', capsize=5, color=(45/255, 64/255, 105/255),markersize=4)
    # line1 = errorbar_container1[0]
    line1, cap1, bar1 = errorbar_container1
    
    # Plot fit efficiencies if provided
    if eff_fit_trad is not None and err_fit_trad is not None:
        errorbar_container3 = ax.errorbar(bin_centers, eff_fit_trad, yerr=err_fit_trad, xerr=bin_widths,
                                         fmt='--o', capsize=5, color=(45/255, 64/255, 105/255), markersize=4, alpha=0.8)
        # line3 = errorbar_container3[0]
        line3, cap3, bar3 = errorbar_container3
    
    # Plot ML method efficiency
    errorbar_container2 = ax.errorbar(bin_centers, eff_ml, yerr=err_ml, xerr=bin_widths,
                                     fmt='-o', capsize=5, color=(225/255, 128/255, 96/255), markersize=4)
    # line2 = errorbar_container2[0]
    line2, cap2, bar2 = errorbar_container2
    
    if eff_fit_ml is not None and err_fit_ml is not None:
        errorbar_container4 = ax.errorbar(bin_centers, eff_fit_ml, yerr=err_fit_ml, xerr=bin_widths,
                                         fmt='--o', capsize=5, color=(225/255, 128/255, 96/255), markersize=4, alpha=0.8)
        # line4 = errorbar_container4[0]
        line4, cap4, bar4 = errorbar_container4

    # Set plot attributes
    ax.set_xlabel(xlabel)
    if track_type == "Good":
        ylabel = 'Track Efficiency'
        loc='lower right'
    elif track_type == "Charge":
        ylabel = f'Track {track_type} Efficiency'
        loc='lower right'
    elif track_type == "Fake" or track_type == "Clone":
        ylabel = f'Track {track_type} Efficiency'
        loc='lower right'
    ax.set_ylabel(ylabel)
    ax.set_ylim(ylim) 


    ax.text(0.02, 0.965, r'BESIII $\it{Simulation}$',
            fontsize=10,
            ha='left', va='top',
            transform=ax.transAxes,
            color='black')
    
    ax.text(0.90, 0.97, f'{data_type}',
            fontsize=10,
            ha='right', va='top',
            transform=ax.transAxes,
            color='black')

    handles = [(line1, cap1[0], bar1[0])]
    labels = ['BOSS Finder']
    
    handles.append((line2, cap2[0], bar2[0]))
    labels.append('GNN Finder')
    
    if eff_fit_trad is not None and err_fit_trad is not None:
        handles.append((line3, cap3[0], bar3[0]))
        labels.append('BOSS Fitter')
    if eff_fit_ml is not None and err_fit_ml is not None:
        handles.append((line4, cap4[0], bar4[0]))
        labels.append('GNN Fitter')
    
    ax.legend(handles=handles, labels=labels, loc=loc, ncol=2, frameon=True)

def plot_configs(
    ax, data_type, bin_centers, bin_widths, xlabel, ylim,
    eff_trad, err_trad, 
    eff_ml, err_ml,
    eff_fit_trad, err_fit_trad,
    eff_fit_ml, err_fit_ml,
    track_type, is_charge=False,
    plot_finder=True,  # 新增参数，控制是否绘制finder相关
    plot_fitter=True   # 新增参数，控制是否绘制fitter相关
):
    # Plot traditional method efficiency（finder）
    if plot_finder:
        errorbar_container1 = ax.errorbar(bin_centers, eff_trad, yerr=err_trad, xerr=bin_widths,
                                          fmt='-o', capsize=5, color=(45/255, 64/255, 105/255), markersize=4)
        line1, cap1, bar1 = errorbar_container1

    # Plot fit efficiencies if provided（fitter）
    if plot_fitter:
        errorbar_container3 = ax.errorbar(bin_centers, eff_fit_trad, yerr=err_fit_trad, xerr=bin_widths,
                                          fmt='--o', capsize=5, color=(45/255, 64/255, 105/255), markersize=4, alpha=0.8)
        line3, cap3, bar3 = errorbar_container3

    # Plot ML method efficiency（finder）
    if plot_finder:
        errorbar_container2 = ax.errorbar(bin_centers, eff_ml, yerr=err_ml, xerr=bin_widths,
                                          fmt='-o', capsize=5, color=(225/255, 128/255, 96/255), markersize=4)
        line2, cap2, bar2 = errorbar_container2

    if plot_fitter:
        errorbar_container4 = ax.errorbar(bin_centers, eff_fit_ml, yerr=err_fit_ml, xerr=bin_widths,
                                          fmt='--o', capsize=5, color=(225/255, 128/255, 96/255), markersize=4, alpha=0.8)
        line4, cap4, bar4 = errorbar_container4

    #... 以下保留原本设置坐标轴、图例等逻辑，注意根据plot_finder、plot_fitter控制图例内容...
    ax.set_xlabel(xlabel)
    # 根据 track_type 设置 y 轴标签
    if track_type == "Good":
        ylabel = 'Track Efficiency'
        loc = 'lower right'
    elif track_type == "Charge":
        ylabel = f'Track {track_type} Efficiency'
        loc = 'lower right'
    elif track_type == "Fake" or track_type == "Clone":
        ylabel = f'Track {track_type} Efficiency'
        loc = 'lower right'
    else:
        ylabel = 'Efficiency'
        loc = 'lower right'
    ax.set_ylabel(ylabel)
    ax.set_ylim(ylim)

    # 添加文本标注
    ax.text(
        0.02, 0.965, r'BESIII $\it{Simulation}$',
        fontsize=10, ha='left', va='top',
        transform=ax.transAxes, color='black'
    )
    ax.text(
        0.90, 0.97, f'{data_type}',
        fontsize=10, ha='right', va='top',
        transform=ax.transAxes, color='black'
    )

    # ------------------------------
    # 6. 构建图例内容（根据 plot_finder、plot_fitter 控制显示）
    # ------------------------------
    handles = []
    labels = []

    # 处理 finder 相关图例
    if plot_finder:
        # 传统 finder
        if line1 is not None:
            handles.append((line1, cap1[0], bar1[0]))
            labels.append('BOSS Finder')
        # ML finder
        if line2 is not None:
            handles.append((line2, cap2[0], bar2[0]))
            labels.append('GNN Finder')

    # 处理 fitter 相关图例
    if plot_fitter:
        # 传统 fitter
        if line3 is not None and eff_fit_trad is not None:
            handles.append((line3, cap3[0], bar3[0]))
            labels.append('BOSS Fitter')
        # ML fitter
        if line4 is not None and eff_fit_ml is not None:
            handles.append((line4, cap4[0], bar4[0]))
            labels.append('GNN Fitter')

    # 添加图例（如果有内容需要显示）
    if handles:
        ax.legend(
            handles=handles, labels=labels,
            loc=loc, ncol=2, frameon=True,
            fontsize=9,
        )
    

def get_ylabel(track_type):
    """获取y轴标签"""
    if track_type == "Good":
        return 'Track Efficiency'
    elif track_type == "Charge":
        return f'Track {track_type} Efficiency'
    elif track_type in ["Fake", "Clone"]:
        return f'Track {track_type} Efficiency'
    return 'Efficiency'

def get_legend_location(track_type):
    """获取图例位置"""
    # 可以根据需要调整不同类型轨迹的图例位置
    return 'lower right'

def add_text_annotations(ax, data_type):
    """添加文本注释"""
    ax.text(0.02, 0.965, r'BESIII $\it{Simulation}$',
            fontsize=10,
            ha='left', va='top',
            transform=ax.transAxes,
            color='black')
    
    ax.text(0.90, 0.97, f'{data_type}',
            fontsize=10,
            ha='right', va='top',
            transform=ax.transAxes,
            color='black')

def plot_efficiency(
    common_mc_info_dict,
    data_type,
    track_type, 
    is_charge, 
    track_dict_trad, track_dict_ml, 
    track_mdc_dict_trad, track_mdc_dict_ml,
    track_kal_dict_trad, track_kal_dict_ml,
    x_type, xbins, xlabel, ylim, cache_path
    ):
    """
    track_type: "good" or "fake" or "clone"
    """
    # print(20 * "=")
    # print(f"Plotting track efficiency for track_type: {track_type}, x_type: {x_type}, is_charge: {is_charge}")
    cache_key_mc = f"mc_{x_type}_denominator"
    denominator = cache_results(
        compute_denominator,
        common_mc_info_dict,
        x_type, xbins,
        cache_path=cache_path,
        cache_key=cache_key_mc
    )
    print(f"mc denominator: {denominator}")
    # traditional track efficiency and fit efficiency
    cache_key_trad_num = get_cache_key("trad", track_type, x_type, "numerator", is_charge=is_charge)
    finder_numerator_trad, fitter_numerator_trad = cache_results(
        compute_numerator,
        common_mc_info_dict, track_type, x_type, 
        track_dict_trad, track_mdc_dict_trad, track_kal_dict_trad, 
        xbins, is_charge=is_charge,
        cache_path=cache_path,
        cache_key=cache_key_trad_num
    )
    cache_key_trad_eff = get_cache_key("trad", track_type, x_type, "efficiency", is_charge=is_charge)
    eff_trad, err_trad, total_eff_trad, total_err_trad = cache_results(
        compute_efficiency,
        finder_numerator_trad, denominator,
        cache_path=cache_path,
        cache_key=cache_key_trad_eff
    )
    cache_key_trad_fit_eff = get_cache_key("trad", track_type, x_type, "fit_efficiency", is_charge=is_charge)
    fit_eff_trad, fit_eff_err_trad, total_fit_eff_trad, total_fit_err_trad = cache_results(
        compute_efficiency,
        fitter_numerator_trad, denominator,
        cache_path=cache_path,
        cache_key=cache_key_trad_fit_eff
    )
    print(f"finder_numerator_trad: {finder_numerator_trad}")
    print(f"fitter_numerator_trad: {fitter_numerator_trad}")
    # ml track efficiency and fit efficiency
    cache_key_ml_num = get_cache_key("ml", track_type, x_type, "numerator", is_charge=is_charge)
    finder_numerator_ml, fitter_numerator_ml = cache_results(
        compute_numerator,
        common_mc_info_dict, track_type, x_type, 
        track_dict_ml, track_mdc_dict_ml, track_kal_dict_ml,
        xbins, is_charge=is_charge,
        cache_path=cache_path,
        cache_key=cache_key_ml_num
    )
    cache_key_ml_eff = get_cache_key("ml", track_type, x_type, "efficiency", is_charge=is_charge)
    eff_ml, err_ml, total_eff_ml, total_err_ml = cache_results(
        compute_efficiency,
        finder_numerator_ml, denominator,
        cache_path=cache_path,
        cache_key=cache_key_ml_eff
    )
    cache_key_ml_fit_eff = get_cache_key("ml", track_type, x_type, "fit_efficiency", is_charge=is_charge)
    fit_eff_ml, fit_eff_err_ml, total_fit_eff_ml, total_fit_err_ml = cache_results(
        compute_efficiency,
        fitter_numerator_ml, denominator,
        cache_path=cache_path,
        cache_key=cache_key_ml_fit_eff
    )
    print(f"finder_numerator_ml: {finder_numerator_ml}")
    print(f"fitter_numerator_ml: {fitter_numerator_ml}")
    
    table_data = [
        ["params", "trad", "ML", "unit"],
        ["Y", track_type, track_type, ""],
        ["X", x_type, x_type, ""],
        ["Finder eff", f"{total_eff_trad:.4f} ± {total_err_trad:.4f}", 
                  f"{total_eff_ml:.4f} ± {total_err_ml:.4f}", ""],
        ["Fitter eff", f"{total_fit_eff_trad:.4f} ± {total_fit_err_trad:.4f}", 
                    f"{total_fit_eff_ml:.4f} ± {total_fit_err_ml:.4f}", ""],
    ]

    print("\n" + "="*50)
    print(f"Table (track_type: {track_type}, x_type: {x_type})")
    print(tabulate(table_data, headers="firstrow", tablefmt="grid"))
    print("="*50 + "\n")

    bin_centers = (xbins[:-1] + xbins[1:]) / 2
    bin_widths = (xbins[1:] - xbins[:-1]) / 2

    # fig, ax = plt.subplots(figsize=(4, 3))
    # plot_configs(ax, data_type, bin_centers, bin_widths, xlabel, ylim, 
    #              eff_trad, err_trad, eff_ml, err_ml,
    #              fit_eff_trad, fit_eff_err_trad,
    #              fit_eff_ml, fit_eff_err_ml,
    #              track_type=track_type,
    #              is_charge=is_charge)

    


    # fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8, 3))  # 比原来的(12,5)小很多
    ax1.set_position([0.08, 0.15, 0.4, 0.7])  # 左子图：左0.08，下0.15，宽0.4，高0.7
    ax2.set_position([0.55, 0.15, 0.4, 0.7])

    plt.subplots_adjust(
        left=0.1,    # 左边距
        right=0.9,   # 右边距
        top=0.9,     # 上边距
        bottom=0.1,  # 下边距
        wspace=0.3   # 子图之间的宽度间距
    )
    # ax1 绘制 finder 相关（不绘制 fitter ）
    plot_configs(ax1, data_type, bin_centers, bin_widths, xlabel, ylim, 
                eff_trad, err_trad, eff_ml, err_ml,
                fit_eff_trad, fit_eff_err_trad,
                fit_eff_ml, fit_eff_err_ml,
                track_type=track_type,
                is_charge=is_charge,
                plot_finder=True,
                plot_fitter=False)
    ax1.set_xlim(xbins[0], xbins[-1])
    # ax2 绘制 fitter 相关（不绘制 finder ）
    plot_configs(ax2, data_type, bin_centers, bin_widths, xlabel, ylim, 
                eff_trad, err_trad, eff_ml, err_ml,
                fit_eff_trad, fit_eff_err_trad,
                fit_eff_ml, fit_eff_err_ml,
                track_type=track_type,
                is_charge=is_charge,
                plot_finder=False,
                plot_fitter=True)
    ax2.set_xlim(xbins[0], xbins[-1])

    plt.tight_layout()
    return fig

        