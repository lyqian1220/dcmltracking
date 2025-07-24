import matplotlib.pyplot as plt
import numpy as np
from match.matcher import Match
from match import metrics
from performance import config
from performance.initializer import get_cache_key, cache_results, load_evt
from performance import data_loader
import pybes3 as p3 
import joblib
import os
from scipy.stats import norm
from matplotlib.backends.backend_pdf import PdfPages
from scipy.optimize import curve_fit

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

def match_good_charge_track(evt, evt_label, mc_dict, good_track_dict, track_type, param_name,  cache_path):
    
    if track_type == "Mdc":
        track_dict = data_loader.load_tracks_info(evt, evt_label, track_type, cache_path)
    elif track_type == "Kal":
        track_dict = data_loader.load_tracks_info(evt, evt_label, track_type, cache_path)
    else:
        raise ValueError(f"Invalid track_type: {track_type}, must be 'Mdc' or 'Kal'")
    
    # 提取当前类型的data和diff
    param_data = []
    param_diff = []
    for i, (evt_good_dict, evt_type_dict, evt_mc_dict) in enumerate(zip(good_track_dict, track_dict, mc_dict)):
        # print(f"Processing event {i}...")
        if not evt_good_dict:
            continue
        
        for trkid, track in evt_good_dict.items():
            track_rec_dict = track.get('Rec', {})
            trackIndex = next(iter(track_rec_dict.keys()))  # 获取唯一trackIndex
            
            # 获取电荷并判断
            type_q = evt_type_dict[trkid][track_type]["charge"]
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

def fit_and_plot_gaussian(ax, data, bins, track_type, linestyle, label_prefix, param_name, is_rk=True):
    if track_type == "Mdc":
        color = 'orange'
    elif track_type == "Kal":
        color = 'blue'

    # Create histogram
    n, bins, _ = ax.hist(data, bins=bins, color=color, histtype='step', fill=True)
    
    # Initial guess for parameters [mu, sigma, amplitude]
    initial_guess = [np.mean(data), np.std(data), np.max(n) * (bins[1] - bins[0])]
    
    # Calculate bin centers for fitting
    bin_centers = (bins[:-1] + bins[1:]) / 2
    
    try:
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
        
    except RuntimeError:
        print(f"Warning: Gaussian fit failed for {label_prefix}")
        return
    
    if label_prefix == "BOSS":
        text = f"{track_type}Track:\n{label_prefix}+Kal"
    elif is_rk:
        text = f"{track_type}Track:\n{label_prefix}+Kal+RK"
    else:
        text = f"{track_type}Track:\n{label_prefix}+Kal+NoRK"

    ax.text(0.02, 0.98, text, transform=ax.transAxes, fontsize=18, 
            verticalalignment='top', horizontalalignment='left')

    ax.set_xlabel(f'{param_name}_{label_prefix.lower()} - {param_name}_truth')
    ax.set_ylabel('Counts')
    ax.set_title(f'{param_name} Difference ({label_prefix} - Truth)')
    # ax.legend(loc='upper right', fontsize=15, handlelength=1.0, framealpha=0.0)
    ax.grid(True, alpha=0.3)

def plot(
    mc_dict, evt_trad, evt_ml, 
    good_track_dict_trad, good_track_dict_ml,
    track_type, param_name="dr", 
    is_rk=True, cache_path=DEFAULT_CACHE_PATH
    ):
    
    param_truth_cache_key = f"mc_truth_{param_name}_dict"
    param_truth = cache_results(
        get_mc_truth_data,
        mc_dict, param_name,
        cache_path=cache_path,
        cache_key=param_truth_cache_key
        )

    param_trad, param_diff_trad = match_good_charge_track(evt_trad, "trad", mc_dict, good_track_dict_trad, track_type, param_name, cache_path)
    param_ml, param_diff_ml = match_good_charge_track(evt_ml, "ml", mc_dict, good_track_dict_ml, track_type, param_name, cache_path)

    # Get configuration for bins
    if is_rk:
        config_data = config.resolution_config(param_name)
    else:
        config_data = config.resolution_config_MDC(param_name)

    param_bins = np.linspace(config_data["range_min"], config_data["range_max"], config_data["num_bins"])
    diff_bins = np.linspace(config_data["diff_range_min"], config_data["diff_range_max"], config_data["diff_num_bins"])

    # Create figure with three subplots (1 row, 3 columns)
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(18, 6))
    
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
    fit_and_plot_gaussian(ax3, param_diff_ml, diff_bins, track_type, '-', 'GNN', param_name, is_rk)

    # Adjust layout to prevent overlap
    plt.tight_layout()
    
    return fig

    
        
