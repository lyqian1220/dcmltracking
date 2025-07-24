import matplotlib.pyplot as plt
import numpy as np
import pybes3 as p3

from match import metrics
from match.matcher import Match
from performance.initializer import get_cache_key, cache_results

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

def compute_denominator(mc_dict, x_type, xbins):
    denominator = np.zeros(len(xbins) - 1)
    for evt_mc_dict in mc_dict: 
        if not evt_mc_dict:
            continue
        for track_idx, mc_info in evt_mc_dict.items():
            xvar = mc_info["Mc"][x_type]
            bin_idx = np.searchsorted(xbins, xvar, side='right') - 1
            if 0 <= bin_idx < len(denominator):
                denominator[bin_idx] += 1
    return denominator

def compute_numerator(
    mc_dict, evt, 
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
        track_dict, mc_dict, track_mdc_dict, track_kal_dict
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

def plot_configs(
    ax, bin_centers, bin_widths, xlabel, ylim,
    eff_trad, err_trad, 
    eff_ml, err_ml,
    eff_fit_trad, err_fit_trad,
    eff_fit_ml, err_fit_ml,
    track_type,is_charge=False,
    ):
    
    
    # Plot traditional method efficiency
    errorbar_container1 = ax.errorbar(bin_centers, eff_trad, yerr=err_trad, xerr=bin_widths,
                                     fmt='-o', capsize=0, color=(45/255, 64/255, 105/255),markersize=4)
    line1 = errorbar_container1[0]
    
    # Plot fit efficiencies if provided
    if eff_fit_trad is not None and err_fit_trad is not None:
        errorbar_container3 = ax.errorbar(bin_centers, eff_fit_trad, yerr=err_fit_trad, xerr=bin_widths,
                                         fmt='--o', capsize=0, color=(45/255, 64/255, 105/255), markersize=4, alpha=0.8)
        line3 = errorbar_container3[0]
    
    # Plot ML method efficiency
    errorbar_container2 = ax.errorbar(bin_centers, eff_ml, yerr=err_ml, xerr=bin_widths,
                                     fmt='-o', capsize=0, color=(225/255, 128/255, 96/255), markersize=4)
    line2 = errorbar_container2[0]
    
    if eff_fit_ml is not None and err_fit_ml is not None:
        errorbar_container4 = ax.errorbar(bin_centers, eff_fit_ml, yerr=err_fit_ml, xerr=bin_widths,
                                         fmt='--o', capsize=0, color=(225/255, 128/255, 96/255), markersize=4, alpha=0.8)
        line4 = errorbar_container4[0]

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
        loc='upper right'
    ax.set_ylabel(ylabel)
    # ax.set_title(title)
    # ax.grid(True)
    ax.set_ylim(ylim) 

    handles = [line1, line2]
    labels = ['BOSS Finder', 'GNN Finder']
    if eff_fit_trad is not None and err_fit_trad is not None:
        handles.append(line3)
        labels.append('BOSS Fitter')
    if eff_fit_ml is not None and err_fit_ml is not None:
        handles.append(line4)
        labels.append('GNN Fitter')
    
    ax.legend(handles=handles, labels=labels, loc=loc, ncol=2, frameon=True)

def plot_efficiency(
    mc_dict, 
    track_type, 
    is_charge, 
    evt_trad, evt_ml, 
    track_dict_trad, track_dict_ml, 
    track_mdc_dict_trad, track_mdc_dict_ml,
    track_kal_dict_trad, track_kal_dict_ml,
    x_type, xbins, xlabel, ylim, cache_path
    ):
    """
    track_type: "good" or "fake" or "clone"
    """
    print(20 * "=")
    print(f"Plotting track efficiency for track_type: {track_type}, x_type: {x_type}, is_charge: {is_charge}")
    cache_key_mc = f"mc_{x_type}_denominator"
    denominator = cache_results(
        compute_denominator,
        mc_dict, x_type, xbins,
        cache_path=cache_path,
        cache_key=cache_key_mc
    )
    print(f"mc denominator: {denominator}")
    # traditional track efficiency and fit efficiency
    cache_key_trad_num = get_cache_key("trad", track_type, x_type, "numerator", is_charge=is_charge)
    finder_numerator_trad, fitter_numerator_trad = cache_results(
        compute_numerator,
        mc_dict, evt_trad, track_type, x_type, 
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
        mc_dict, evt_ml, track_type, x_type, 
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

    bin_centers = (xbins[:-1] + xbins[1:]) / 2
    bin_widths = (xbins[1:] - xbins[:-1]) / 2

    fig, ax = plt.subplots(figsize=(5, 4))
    plot_configs(ax, bin_centers, bin_widths, xlabel, ylim, 
                 eff_trad, err_trad, eff_ml, err_ml,
                 fit_eff_trad, fit_eff_err_trad,
                 fit_eff_ml, fit_eff_err_ml,
                 track_type=track_type,
                 is_charge=is_charge)

    ax.set_xlim(xbins[0], xbins[-1])
    plt.tight_layout()

    return fig


        