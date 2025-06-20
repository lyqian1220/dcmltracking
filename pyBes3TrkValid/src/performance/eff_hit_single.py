# -*- coding: utf-8 -*-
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

def plot_pt_efficiency(x_trad, eff_trad, x_ml, eff_ml, xlabel, color_trad='royalblue', color_ml='coral'):

    plt.figure(figsize=(10, 6))

    # bins = np.linspace(np.percentile(np.concatenate([x_trad, x_ml]), 1),
    #                   np.percentile(np.concatenate([x_trad, x_ml]), 99), 25)

    bins_pt = np.concatenate([
    np.linspace(0.05, 0.4, 12),
    np.linspace(0.4, 1.5, 6+1)[1:]])

    # 传统方法曲线
    eff_mean, edges = np.histogram(x_trad, bins=bins_pt, weights=eff_trad)
    counts, _ = np.histogram(x_trad, bins=bins_pt)
    eff_binned = np.divide(eff_mean, counts, out=np.zeros_like(eff_mean), where=(counts>0))
    plt.step(edges[:-1], eff_binned, where='post',
             color=color_trad, linewidth=2, label='Traditional')

    # 机器学习方法曲线
    eff_mean_ml, _ = np.histogram(x_ml, bins=bins_pt, weights=eff_ml)
    counts_ml, _ = np.histogram(x_ml, bins=bins_pt)
    eff_binned_ml = np.divide(eff_mean_ml, counts_ml, out=np.zeros_like(eff_mean_ml), where=(counts_ml>0))
    plt.step(edges[:-1], eff_binned_ml, where='post',
             color=color_ml, linewidth=2, linestyle='--', label='Machine Learning')

    # 误差带（仅显示传统方法的误差）
    err = 1.96 * np.sqrt((eff_binned*(1-eff_binned)/counts) + (0.5/counts)**2)
    plt.fill_between(edges[:-1], eff_binned-err, eff_binned+err,
                     step='post', alpha=0.2, color=color_trad)

    # 若要显示ML误差（调试时使用）
    err_ml = 1.96 * np.sqrt((eff_binned_ml*(1-eff_binned_ml)/counts_ml) + (0.5/counts_ml)**2)
    plt.fill_between(edges[:-1], eff_binned_ml-err_ml, eff_binned_ml+err_ml,
                 step='post', alpha=0.1, color=color_ml)

    # 美化图形
    plt.xlabel(xlabel, fontsize=12)
    plt.ylabel('Hit Efficiency', fontsize=12)
    plt.grid(True, alpha=0.3)
    plt.ylim(0, 1.1)
    plt.legend(title="Method", framealpha=1, loc='lower right',fontsize=15)


def plot_cos_efficiency(x_trad, eff_trad, x_ml, eff_ml, xlabel, color_trad='royalblue', color_ml='coral'):

    plt.figure(figsize=(10, 6))

    bins = np.linspace(np.percentile(np.concatenate([x_trad, x_ml]), 1),
                      np.percentile(np.concatenate([x_trad, x_ml]), 99), 25)

    # 传统方法曲线
    eff_mean, edges = np.histogram(x_trad, bins=bins, weights=eff_trad)
    counts, _ = np.histogram(x_trad, bins=bins)
    eff_binned = np.divide(eff_mean, counts, out=np.zeros_like(eff_mean), where=(counts>0))
    plt.step(edges[:-1], eff_binned, where='post',
             color=color_trad, linewidth=2, label='Traditional')

    # 机器学习方法曲线
    eff_mean_ml, _ = np.histogram(x_ml, bins=bins, weights=eff_ml)
    counts_ml, _ = np.histogram(x_ml, bins=bins)
    eff_binned_ml = np.divide(eff_mean_ml, counts_ml, out=np.zeros_like(eff_mean_ml), where=(counts_ml>0))
    plt.step(edges[:-1], eff_binned_ml, where='post',
             color=color_ml, linewidth=2, linestyle='--', label='Machine Learning')

    # 误差带（仅显示传统方法的误差）
    err = 1.96 * np.sqrt((eff_binned*(1-eff_binned)/counts) + (0.5/counts)**2)
    plt.fill_between(edges[:-1], eff_binned-err, eff_binned+err,
                     step='post', alpha=0.2, color=color_trad)

    # 若要显示ML误差（调试时使用）
    err_ml = 1.96 * np.sqrt((eff_binned_ml*(1-eff_binned_ml)/counts_ml) + (0.5/counts_ml)**2)
    plt.fill_between(edges[:-1], eff_binned_ml-err_ml, eff_binned_ml+err_ml,
                 step='post', alpha=0.1, color=color_ml)

    # 美化图形
    plt.xlabel(xlabel, fontsize=12)
    plt.ylabel('Hit Efficiency', fontsize=12)
    plt.grid(True, alpha=0.3)
    plt.ylim(0, 1.1)
    plt.legend(title="Method", framealpha=1, loc='lower right',fontsize=15)



if __name__ == "__main__":
    #traditional data
    print("***** Trad part *****")
    file_trad = uproot.open("/afs/ihep.ac.cn/users/l/lyqian1220/sharefs/files/Root/10w_test_decay/single_-11.root")

    mcPar_dir = "/afs/ihep.ac.cn/users/l/lyqian1220/sharefs/files/csv/10w_test_decay/mcPar/pm11/"
    pred_file = "/afs/ihep.ac.cn/users/l/lyqian1220/hpcfs/besgnn/results/single_10w_decay_phy/pm11_results.csv"
    output_dir = "./eff_hit_single_png/single_10w_decay/"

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
        ["nRecHits", "nRecPartHits", "mcPartHits", "pt", "costheta"],
        library="np"
    )

    data_trad = {
        key: value[first_condition_trad] for key, value in data_trad.items()
    }


    nRecHits_trad = data_trad["nRecHits"]
    nRecPartHits_trad = data_trad["nRecPartHits"]
    nMcPartHits_trad = data_trad["mcPartHits"]
    pt_trad = data_trad["pt"]
    cos_trad = data_trad["costheta"]

    filtered_indices = np.where(first_condition_trad)[0]
    low_pt_indices = np.where(pt_trad < 0.2)[0]
    original_event_indices = filtered_indices[low_pt_indices]

    # print(f"[传统方法] pT < 0.2 GeV/c 的事例号 (原始文件中的事件编号):")
    # print(len(original_event_indices))
    # print(original_event_indices)


    eff = np.divide(nRecPartHits_trad, nMcPartHits_trad,
               out=np.zeros_like(nRecPartHits_trad, dtype=float),
               where=(nMcPartHits_trad != 0))

    eff = np.nan_to_num(eff, nan=0.0, posinf=0.0, neginf=0.0)


    #ml data
    print("***** ML part *****")

    mcPar_df = load_raw_data(mcPar_dir)
    pred_df = pd.read_csv(pred_file)
    merged_df = align_data(mcPar_df, pred_df)
    data_ml = calculate_physics(merged_df)

    pt_ml = data_ml["pt"]
    cos_ml = data_ml["costheta"]
    eff_ml = data_ml["efficiency"]
    purity_ml = data_ml["purity"]

    n_trad_low_pt = np.sum(pt_trad < 0.2)

    # 计算机器学习方法中 pT < 0.2 的事例数
    n_ml_low_pt = np.sum(pt_ml < 0.2)

    # print(f"[传统方法] pT < 0.2 GeV/c 的事例数: {n_trad_low_pt}")
    # print(f"[机器学习] pT < 0.2 GeV/c 的事例数: {n_ml_low_pt}")

    # 绘制pT对比图
    plot_pt_efficiency(pt_trad, eff, pt_ml, eff_ml, r'$p_{T}(e^+)/\mathrm{GeV}$')
    plt.title('Hit Efficiency for Particle \e+', pad=20)
    plt.tight_layout()
    plt.savefig(f'{output_dir}pm11_pt_phy.png', dpi=300, bbox_inches='tight')
    plt.show()

    # 绘制cosθ对比图
    plot_cos_efficiency(cos_trad, eff, cos_ml, eff_ml, r'$\cos\theta(e^+)$',
                            color_trad='forestgreen', color_ml='mediumpurple')
    plt.title('Hit Efficiency for Particle \e+', pad=20)
    plt.tight_layout()
    plt.savefig(f'{output_dir}pm11_costheta_phy.png', dpi=300, bbox_inches='tight')
    plt.show()
