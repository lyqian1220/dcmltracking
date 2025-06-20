import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
from scipy.optimize import curve_fit
import uproot



def load_raw_data(data_dir):
    all_files = list(Path(data_dir).glob("*.csv"))

    raw_dfs = []
    for f in all_files:
        df = pd.read_csv(f)
        required_cols = ["event",  "particleProperty",
                        "initialFourMomentumx", "initialFourMomentumy", "initialFourMomentumz"]
        if not set(required_cols).issubset(df.columns):
            missing = set(required_cols) - set(df.columns)
            raise ValueError(f"File {f.name} lack: {missing}")
        raw_dfs.append(df)
    
    full_df = pd.concat(raw_dfs, ignore_index=True)
    print(f"mcPar: {len(all_files)} files, {len(full_df)} events.")
    return full_df

def align_data(raw_df, pred_df):

    pred_gby = pred_df.groupby('event').size()
    evt_counts = pred_gby.count()

    event_counts = pred_df['event'].value_counts()
    single_events = event_counts[event_counts == 1].index
    single_event_df = pred_df[pred_df['event'].isin(single_events)].copy()
    
    print(f"pred: {evt_counts} evts, {len(pred_df)} trks.")
    print(f"filtered: {len(single_events)} evts, {len(single_event_df)} trks.")
    merged = pd.merge(
        raw_df,
        single_event_df,
        left_on=["event", "particleProperty"],
        right_on=["t_event", "t_particle"],
        how="inner"
    )
    
    if len(merged) == 0:
        raise ValueError("No matched data!!")
    
    print("Matched finished!")
    
    return merged

def calculate_physics(merged_df):
   
    merged_df['pt'] = np.hypot(merged_df['initialFourMomentumx'], merged_df['initialFourMomentumy'])
    merged_df['p'] = np.sqrt(merged_df['initialFourMomentumx']**2 + merged_df['initialFourMomentumy']**2 + merged_df['initialFourMomentumz']**2)
    merged_df['costheta'] = merged_df['initialFourMomentumz']/merged_df['p']
    
    return merged_df


if __name__ == "__main__":
    #traditional data
    print("***** Trad part *****")
    file_trad = uproot.open("/afs/ihep.ac.cn/users/l/lyqian1220/sharefs/files/Root/10w_test_decay/single_-11.root")

    mcPar_dir = "/afs/ihep.ac.cn/users/l/lyqian1220/sharefs/files/csv/10w_test_decay/mcPar/pm11/"
    pred_file = "/afs/ihep.ac.cn/users/l/lyqian1220/hpcfs/besgnn/results/single_10w_decay/pm11_results.csv"
    pred_file_phy = "/afs/ihep.ac.cn/users/l/lyqian1220/hpcfs/besgnn/results/single_10w_decay_phy/pm11_results.csv"
    output_dir = "./eff_track_single_png/single_10w_decay/"

    tracks_trad = file_trad["tracks"]
    event_trad = file_trad["event"]

    len_trks = tracks_trad.num_entries
    len_evt = event_trad.num_entries
    
    nTrk_trad = tracks_trad["nTracks"].array(library="np")
    # nEvt_trad = event_trad["evt"].array(library="np")

    first_condition_trad = (nTrk_trad == 1)
    len_trks_filtered = np.sum(first_condition_trad)

    # filtered_event_ids = nEvt_trad[first_condition_trad]
    # len_evt_filtered = len(np.unique(filtered_event_ids))
    print(f"filtered: {len_trks} trks,{len_trks_filtered} trks")
    
    data_trad = tracks_trad.arrays(
        ["nRecHits", "nRecPartHits", "mcPartHits","pt", "costheta"],
        library="np"
    )

    data_trad = {
        key: value[first_condition_trad] for key, value in data_trad.items()
    }
    
    # nRecHits_trad = data_trad["nRecHits"]
    nRecPartHits_trad = data_trad["nRecPartHits"]
    nMcPartHits_trad = data_trad["mcPartHits"]
    pt_trad = data_trad["pt"]
    cos_trad = data_trad["costheta"]
    
    condition_trad = ((nRecPartHits_trad / nMcPartHits_trad >= 0.5))
    
    #ml data
    print("***** ML part *****")
    

    mcPar_df = load_raw_data(mcPar_dir)

    pred_df = pd.read_csv(pred_file)
    merged_df = align_data(mcPar_df, pred_df)
    data_ml = calculate_physics(merged_df)

    pred_df_phy = pd.read_csv(pred_file_phy)
    merged_df_phy = align_data(mcPar_df, pred_df_phy)
    data_ml_phy = calculate_physics(merged_df_phy)
    
    pt_ml = data_ml["pt"]
    cos_ml = data_ml["costheta"]
    eff_ml = data_ml["efficiency"]

    pt_ml_phy = data_ml_phy["pt"]
    cos_ml_phy = data_ml_phy["costheta"]
    eff_ml_phy = data_ml_phy["efficiency"]

    condition_ml = ((eff_ml >= 0.5))
    condition_ml_phy = ((eff_ml_phy >= 0.5))

    #Strat eff calculation
    pt_bins = np.linspace(0.05, 0.2, 10)
    cos_bins = np.linspace(-0.93, 0.93, 21)

    eff_pt_ml_list = []
    eff_pt_trad_list = []
    pt_centers = []
    eff_pt_ml_err = []
    eff_pt_trad_err = []
    
    for i in range(len(pt_bins) - 1):
        bin_mask_ml = (pt_ml >= pt_bins[i]) & (pt_ml < pt_bins[i + 1])
        bin_mask_trad = (pt_trad >= pt_bins[i]) & (pt_trad < pt_bins[i + 1])
        
        #ml part
        total_ml_in_bin = np.sum(bin_mask_ml)
        good_ml_in_bin = np.sum(bin_mask_ml & condition_ml)

        if total_ml_in_bin > 0:
            eff_pt_ml = good_ml_in_bin / total_ml_in_bin
            eff_pt_ml_err.append(np.sqrt(eff_pt_ml * (1 - eff_pt_ml) / total_ml_in_bin))
        else:
            eff_pt_ml = 0
            eff_pt_ml_err.append(0)
        eff_pt_ml_list.append(eff_pt_ml)
        
        #traditional part
        total_trad_in_bin = np.sum(bin_mask_trad)
        good_trad_in_bin = np.sum(bin_mask_trad & condition_trad)

        if total_trad_in_bin > 0:
            eff_pt_trad = good_trad_in_bin / total_trad_in_bin
            eff_pt_trad_err.append(np.sqrt(eff_pt_trad * (1 - eff_pt_trad) / total_trad_in_bin))
        else:
            eff_pt_trad = 0
            eff_pt_trad_err.append(0)
        eff_pt_trad_list.append(eff_pt_trad)

        pt_centers.append((pt_bins[i] + pt_bins[i + 1]) / 2)
    
    
    hpt_diff = np.array(eff_pt_ml_list) - np.array(eff_pt_trad_list)
    hpt_diff_err = np.sqrt(np.array(eff_pt_ml_err) ** 2 + np.array(eff_pt_trad_err) ** 2)
    
    eff_cos_ml_list = []
    eff_cos_trad_list = []
    cos_centers = []
    eff_cos_ml_err = []
    eff_cos_trad_err = []
    
    for i in range(len(cos_bins) - 1):
        bin_mask_ml = (cos_ml >= cos_bins[i]) & (cos_ml < cos_bins[i + 1])
        bin_mask_trad = (cos_trad >= cos_bins[i]) & (cos_trad < cos_bins[i + 1])
        
        #ml part
        total_ml_in_bin = np.sum(bin_mask_ml)
        good_ml_in_bin = np.sum(bin_mask_ml & condition_ml)

        if total_ml_in_bin > 0:
            eff_cos_ml = good_ml_in_bin / total_ml_in_bin
            eff_cos_ml_err.append(np.sqrt(eff_cos_ml * (1 - eff_cos_ml) / total_ml_in_bin))
        else:
            eff_cos_ml = 0
            eff_cos_ml_err.append(0)
        eff_cos_ml_list.append(eff_cos_ml)
        
        #traditional part
        total_trad_in_bin = np.sum(bin_mask_trad)
        good_trad_in_bin = np.sum(bin_mask_trad & condition_trad)

        if total_trad_in_bin > 0:
            eff_cos_trad = good_trad_in_bin / total_trad_in_bin
            eff_cos_trad_err.append(np.sqrt(eff_cos_trad * (1 - eff_cos_trad) / total_trad_in_bin))
        else:
            eff_cos_trad = 0
            eff_cos_trad_err.append(0)
        eff_cos_trad_list.append(eff_cos_trad)

        cos_centers.append((cos_bins[i] + cos_bins[i + 1]) / 2)
    
    
    hcos_diff = np.array(eff_cos_ml_list) - np.array(eff_cos_trad_list)
    hcos_diff_err = np.sqrt(np.array(eff_cos_ml_err) ** 2 + np.array(eff_cos_trad_err) ** 2)

    #phy data
    eff_pt_ml_phy_list, eff_pt_ml_phy_err = [], []
    eff_cos_ml_phy_list, eff_cos_ml_phy_err = [], []

    for i in range(len(pt_bins) - 1):
        bin_mask_pt_ml_phy = (pt_ml_phy >= pt_bins[i]) & (pt_ml_phy < pt_bins[i + 1])
        total_pt_ml_phy_in_bin = np.sum(bin_mask_pt_ml_phy)
        good_pt_ml_phy_in_bin = np.sum(bin_mask_pt_ml_phy & condition_ml_phy)
        
        eff_pt_ml_phy = good_pt_ml_phy_in_bin / total_pt_ml_phy_in_bin if total_pt_ml_phy_in_bin > 0 else 0
        eff_pt_ml_phy_list.append(eff_pt_ml_phy)
        eff_pt_ml_phy_err.append(np.sqrt(eff_pt_ml_phy * (1 - eff_pt_ml_phy) / total_pt_ml_phy_in_bin) if total_pt_ml_phy_in_bin > 0 else 0)

    for i in range(len(cos_bins) - 1):
        bin_mask_cos_ml_phy = (cos_ml_phy >= cos_bins[i]) & (cos_ml_phy < cos_bins[i + 1])
        total_cos_ml_phy_in_bin = np.sum(bin_mask_cos_ml_phy)
        good_cos_ml_phy_in_bin = np.sum(bin_mask_cos_ml_phy & condition_ml_phy)
        
        eff_cos_ml_phy = good_cos_ml_phy_in_bin / total_cos_ml_phy_in_bin if total_cos_ml_phy_in_bin > 0 else 0
        eff_cos_ml_phy_list.append(eff_cos_ml_phy)
        eff_cos_ml_phy_err.append(np.sqrt(eff_cos_ml_phy * (1 - eff_cos_ml_phy) / total_cos_ml_phy_in_bin) if total_cos_ml_phy_in_bin > 0 else 0)

    # 3. 计算物理优化数据与传统方法的差异
    hpt_diff_phy = np.array(eff_pt_ml_phy_list) - np.array(eff_pt_trad_list)
    hpt_diff_phy_err = np.sqrt(np.array(eff_pt_ml_phy_err)**2 + np.array(eff_pt_trad_err)**2)

    hcos_diff_phy = np.array(eff_cos_ml_phy_list) - np.array(eff_cos_trad_list)
    hcos_diff_phy_err = np.sqrt(np.array(eff_cos_ml_phy_err)**2 + np.array(eff_cos_trad_err)**2)

    fig, axs = plt.subplots(2, 2, figsize=(12, 6), gridspec_kw={'height_ratios': [3, 1]},dpi=300)
    plt.subplots_adjust(hspace=0.1, wspace=0.3)

    axs[0, 0].errorbar(pt_centers, eff_pt_ml_list, yerr=eff_pt_ml_err, fmt='o', color='darkblue', markerfacecolor='none',alpha=1, label='GNN')
    axs[0, 0].errorbar(pt_centers, eff_pt_ml_phy_list, yerr=eff_pt_ml_phy_err, 
    fmt='s', color='red', markerfacecolor='none', alpha=1, label='GNN(phys)')
    axs[0, 0].errorbar(pt_centers, eff_pt_trad_list, yerr=eff_pt_trad_err, fmt='o', color='blue', alpha=0.6, label='Baseline')
    axs[0, 0].set_ylabel('Rec efficiency')

    y_major_ticks = np.arange(0., 1.01, 0.1)  
    y_minor_ticks = np.arange(0., 1.01, 0.05)

    axs[0, 0].set_yticks(y_major_ticks)
    axs[0, 0].set_yticks(y_minor_ticks, minor=True)
    axs[0, 0].tick_params(axis='y', direction='in', which='both', length=6)
    axs[0, 0].tick_params(axis='x', direction='in', which='both', length=6)
    axs[0, 0].legend(frameon=False, loc='lower right', bbox_to_anchor=(1, 0.1))
    axs[0, 0].yaxis.grid(True)
    axs[0, 0].xaxis.grid(False)

    axs[1, 0].grid(True, which='both', axis='y')
    axs[1, 0].errorbar(pt_centers, hpt_diff, yerr=hpt_diff_err, fmt='o', color='blue', label='diff_GNN')
    axs[1, 0].errorbar(pt_centers, hpt_diff_phy, yerr=hpt_diff_phy_err, 
    fmt='s', color='red', markerfacecolor='none',label='diff_GNN(phys)')
    
    axs[1, 0].tick_params(axis='y', direction='in', which='both', length=6)
    axs[1, 0].tick_params(axis='x', direction='in', which='both', length=6)
    axs[1, 0].set_xlabel(r'$P_{T}(e^+)/\mathrm{GeV}$')
    axs[1, 0].set_ylabel('Difference')
    axs[1, 0].set_ylim(-1, 1)


    axs[0, 1].errorbar(cos_centers, eff_cos_ml_list, yerr=eff_cos_ml_err, fmt='o', color='darkblue', markerfacecolor='none',alpha=1, label='GNN')
    axs[0, 1].errorbar(cos_centers, eff_cos_ml_phy_list, yerr=eff_cos_ml_phy_err, 
    fmt='s', color='red', markerfacecolor='none', alpha=1, label='GNN(phys)')
    axs[0, 1].errorbar(cos_centers, eff_cos_trad_list, yerr=eff_cos_trad_err, fmt='o', color='blue', alpha=0.6, label='Baseline')
    axs[0, 1].set_ylabel('Rec efficiency')
    # axs[0].set_ylim(0.0, 1.1)
    y_cos_major_ticks = np.arange(0.9, 1.01, 0.1)  
    y_cos_minor_ticks = np.arange(0.9, 1.01, 0.05)

    axs[0, 1].set_yticks(y_cos_major_ticks)  # 设置大刻度
    axs[0, 1].set_yticks(y_cos_minor_ticks, minor=True)
    axs[0, 1].tick_params(axis='y', direction='in', which='both', length=6)
    axs[0, 1].tick_params(axis='x', direction='in', which='both', length=6)
    axs[0, 1].legend(frameon=False, loc='lower right', bbox_to_anchor=(1, 0.1))
    axs[0, 1].yaxis.grid(True)
    axs[0, 1].xaxis.grid(False)

    # 第二个子图
    axs[1, 1].grid(True, which='both', axis='y')
    axs[1, 1].errorbar(cos_centers, hcos_diff, yerr=hcos_diff_err, fmt='o', color='blue', label='diff_GNN')
    axs[1, 1].errorbar(cos_centers, hcos_diff_phy, yerr=hcos_diff_phy_err, 
    fmt='s', color='red', markerfacecolor='none', label='diff_GNN(phys)')
    axs[1, 1].tick_params(axis='y', direction='in', which='both', length=6)
    axs[1, 1].tick_params(axis='x', direction='in', which='both', length=6)
    # axs[1].set_xlabel(r'cos$\Theta$(p)')
    axs[1, 1].set_xlabel(r'$\cos \Theta (e^+)$')
    # axs[1].set_xlabel(r'cos$\Theta$($\bar{p}$)/GeV')
    axs[1, 1].set_ylabel('Difference')
    axs[1, 1].set_ylim(-0.1, 0.1)


    plt.savefig(output_dir + "eff_track_pm11_phy_comp.png")
    