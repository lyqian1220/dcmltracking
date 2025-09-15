import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import argparse

def analysis_ambig_norBypeak(args):
    """Core visualization process with global normalization for all categories"""
    df_predHits = pd.read_csv(args.predHits, index_col=False)
    
    # 转换p_lr_ambig为1/-1
    p_lr_ambig_converted = np.where(df_predHits['p_lr_ambig'] > 0.5, 1, -1)
    
    # 定义基础条件
    base_cond = (df_predHits['t_trackIndex'] == 1) & (df_predHits['if_rec'] == 1)
    
    # 定义错误和正确的条件
    wrong_cond_r = ((p_lr_ambig_converted == -1) & (df_predHits['t_lr_ambig'] == 1)) #右错分为左
    wrong_cond_l = ((p_lr_ambig_converted == 1) & (df_predHits['t_lr_ambig'] == -1)) #左错分为右
    correct_cond_r = ((p_lr_ambig_converted == 1) & (df_predHits['t_lr_ambig'] == 1))
    correct_cond_l = ((p_lr_ambig_converted == -1) & (df_predHits['t_lr_ambig'] == -1))
    
    # 筛选数据
    wrong_reco_r = df_predHits[base_cond & wrong_cond_r]
    wrong_reco_l = df_predHits[base_cond & wrong_cond_l]
    correct_reco_r = df_predHits[base_cond & correct_cond_r]
    correct_reco_l = df_predHits[base_cond & correct_cond_l]
    
    # 提取漂移距离数据
    t_rawDriftDist_wrong_r = wrong_reco_r["t_rawDriftDist"]
    t_rawDriftDist_wrong_l = wrong_reco_l["t_rawDriftDist"]
    t_rawDriftDist_correct_r = correct_reco_r["t_rawDriftDist"]
    t_rawDriftDist_correct_l = correct_reco_l["t_rawDriftDist"]

    data_dict = {
        'Correct (Left)': t_rawDriftDist_correct_l.dropna(),
        'Correct (Right)': t_rawDriftDist_correct_r.dropna(),
        'Wrong (Left→Right)': t_rawDriftDist_wrong_l.dropna(),
        'Wrong (Right→Left)': t_rawDriftDist_wrong_r.dropna(),
    }
    
    # 画布设置
    fig, ax = plt.subplots(figsize=(4, 3))
    
    # 样式配置
    style_config = {
        'Correct (Right)': {'color': (45/255, 64/255, 105/255), 'linestyle': '-', 'linewidth': 1},
        'Correct (Left)': {'color': (225/255, 128/255, 96/255), 'linestyle': '-', 'linewidth': 1},
        'Wrong (Right→Left)': {'color': (45/255, 64/255, 105/255), 'linestyle': '--', 'linewidth': 1},
        'Wrong (Left→Right)': {'color': (225/255, 128/255, 96/255), 'linestyle': '--', 'linewidth': 1},
    }
    
    # 计算统一的bins（edges）
    all_valid_data = np.concatenate([data.values for data in data_dict.values() if len(data) > 0])
    if len(all_valid_data) == 0:
        print("警告：无有效数据可绘制")
        return
    
    n_bins = 79  # 可调整 bins 数量控制阶梯密度
    bins = np.histogram_bin_edges(all_valid_data, bins=n_bins)  # edges长度 = n_bins + 1
    
    # 关键修改：计算所有类别的全局最大计数
    all_counts = []
    valid_labels = []
    
    # 第一步：收集所有类别的计数并找到全局最大值
    for label, drift_data in data_dict.items():
        if len(drift_data) < 3:
            print(f"警告：{label} 数据量不足（{len(drift_data)}条），跳过绘制")
            continue
        
        counts, _ = np.histogram(drift_data, bins=bins)
        all_counts.append(counts)
        valid_labels.append(label)
    
    # 计算全局最大计数（所有类别中的最大计数）
    if len(all_counts) == 0:
        print("警告：无足够数据绘制任何类别")
        return
    global_max_count = max([counts.max() for counts in all_counts])
    
    # 第二步：绘制所有类别（均使用全局最大值归一化）
    for i, label in enumerate(valid_labels):
        counts = all_counts[i]
        # 所有类别均使用全局最大值归一化
        counts_norm = counts / global_max_count if global_max_count != 0 else counts
        
        ax.stairs(
            counts_norm,
            bins,
            color=style_config[label]['color'],
            linestyle=style_config[label]['linestyle'],
            linewidth=style_config[label]['linewidth'],
            label=label
        )
    
    # 图表标注
    ax.set_xlabel('Normalized Drift Distance', fontsize=8)
    ax.set_ylabel('Normalized Count (Peak=1)', fontsize=8)  # 标注为全局归一化
    ax.set_title('Correct/Wrong Left/Right Ambiguity vs. Drift Distance', fontsize=8, pad=5)
    ax.legend(fontsize=6, loc='upper right', framealpha=0.9)
    ax.grid(axis='y', linestyle=':', color='gray', alpha=0.4)
    ax.set_ylim(0, 1.15)
    
    # 保存图像
    plt.tight_layout()
    plt.savefig('drift_distance_global_norm.png', dpi=300, bbox_inches='tight')
    print("图像已保存为：drift_distance_global_norm.png")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='BESIII Event visualization')
    parser.add_argument('--predHits', required=True, help='input hits.csv')
    args = parser.parse_args()
    analysis_ambig_norBypeak(args)
