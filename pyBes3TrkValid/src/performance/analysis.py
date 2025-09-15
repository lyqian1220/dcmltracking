import matplotlib.pyplot as plt


def plot_eff_purity_distributions(all_matched_dict):
    eff_values = []
    purity_values = []
    for track_entry in all_matched_dict:
        rec_dict = track_entry.get('Rec', {})
        # 获取Rec中的第一个trackIndex数据
        track_index = next(iter(rec_dict.keys()))
        eff = rec_dict[track_index]['eff']
        purity = rec_dict[track_index]['purity']
        eff_values.append(eff)  # -1表示无效值
        purity_values.append(purity)

    plt.style.use('seaborn-v0_8-ticks')
    
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))
    fig.suptitle('Track Efficiency and Purity Distributions', fontsize=16)
    
    valid_eff = [eff for eff in eff_values if eff != -1]
    ax1.hist(valid_eff, bins=60, color='#1f77b4', alpha=0.7, edgecolor='black')
    ax1.set_title('Distribution of Track Efficiency', fontsize=14)
    ax1.set_xlabel('Efficiency', fontsize=12)
    ax1.set_ylabel('Number of Tracks', fontsize=12)
    ax1.set_yscale('log')
    ax1.set_xlim(0, 1.05)  # 效率范围在0-1之间
    ax1.grid(True, linestyle='--', alpha=0.7)
    
    ax2.hist(purity_values, bins=60, color='#ff7f0e', alpha=0.7, edgecolor='black')
    ax2.set_title('Distribution of Track Purity', fontsize=14)
    ax2.set_xlabel('Purity', fontsize=12)
    ax2.set_ylabel('Number of Tracks', fontsize=12)
    ax2.set_yscale('log')
    ax2.set_xlim(0, 1.05)  # 纯度范围在0-1之间
    ax2.grid(True, linestyle='--', alpha=0.7)
    
    # 调整布局
    # plt.tight_layout(rect=[0, 0, 1, 0.96])  # 预留标题空间
    # plt.savefig("eff_purity.png")

    return fig