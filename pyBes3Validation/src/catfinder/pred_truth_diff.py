import os
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path


os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"

# =============================================
# 配置参数（根据实际路径修改）
# =============================================
raw_data_dir = "/hpcfs/bes/mlgpu/miaofeng/GNN/catfinder/raw"  # 原始数据目录
pred_file = "/hpcfs/bes/mlgpu/miaofeng/GNN/catfinder/results/single0306/evaluation_results.csv"  # 预测文件
events_per_file = 400  # 每个文件读取400个事件
output_dir = "./"  # 输出目录
# =============================================

def extract_last_number(filename):
    """提取文件名中最后一个连续数字（新增函数）"""
    matches = re.findall(r'\d+', filename)
    return int(matches[-1]) if matches else -1  # 无数字返回-1排最后

def load_raw_data(data_dir):
    """按系统顺序加载所有CSV文件并生成全局事件号"""
    all_files = list(Path(data_dir).glob("*.csv"))
    all_files.sort(key=lambda x: extract_last_number(x.name))
    print("检测到的文件顺序:")
    for idx, f in enumerate(all_files):
        print(f"  文件{idx}: {f.name}")
    
    raw_dfs = []
    for file_idx, file_path in enumerate(all_files):
        df = pd.read_csv(file_path).iloc[:events_per_file]
        df["global_event"] = file_idx * events_per_file + df.index  # 全局唯一编号
        raw_dfs.append(df)
    return pd.concat(raw_dfs, ignore_index=True)

def align_and_calculate(raw_df, pred_df):
    """数据对齐与误差计算"""
    # 合并数据
    merged_df = pd.merge(
        raw_df[["global_event", "trackIndex", 
               "initialFourMomentumx", "initialFourMomentumy", "initialFourMomentumz",
               "initialPositionx", "initialPositiony"]],
        pred_df[["event", "track", "momx", "momy", "momz", "posx", "posy"]],
        left_on=["global_event", "trackIndex"],
        right_on=["event", "track"],
        how="inner"
    )
    

    merged_df["p_truth"] = np.linalg.norm(merged_df[["initialFourMomentumx", "initialFourMomentumy", "initialFourMomentumz"]], axis=1)
    merged_df["p_inference"] = np.linalg.norm(merged_df[["momx", "momy", "momz"]], axis=1)
    merged_df["vr_truth"] = np.linalg.norm(merged_df[["initialPositionx", "initialPositiony"]], axis=1)
    merged_df["vr_inference"] = np.linalg.norm(merged_df[["posx", "posy"]], axis=1)
    # 计算误差
    merged_df["delta_p"] = np.linalg.norm(merged_df[["momx", "momy", "momz"]], axis=1) \
                         - np.linalg.norm(merged_df[["initialFourMomentumx", "initialFourMomentumy", "initialFourMomentumz"]], axis=1)
    
    merged_df["delta_vr"] = np.linalg.norm(merged_df[["posx", "posy"]], axis=1) \
                           - np.linalg.norm(merged_df[["initialPositionx", "initialPositiony"]], axis=1)
    return merged_df

def plot_distributions(merged_df):
    """绘制误差分布图"""
    os.makedirs(output_dir, exist_ok=True)
    
    plt.figure(figsize=(14, 6))
    
    # 子图1: 真实动量分布
    plt.subplot(1, 2, 1)
    plt.hist(merged_df["p_truth"], bins=100, color="royalblue", alpha=0.8, edgecolor="black")
    plt.xlabel("p_truth [GeV/c]", fontsize=12)
    plt.ylabel("Counts", fontsize=12)
    plt.title("True Momentum Distribution", fontsize=14)
    plt.grid(ls="--", alpha=0.3)
    
    # 子图2: 预测动量分布
    plt.subplot(1, 2, 2)
    plt.hist(merged_df["p_inference"], bins=100, color="forestgreen", alpha=0.8, edgecolor="black")
    plt.xlabel("p_inference [GeV/c]", fontsize=12)
    plt.ylabel("Counts", fontsize=12)
    plt.title("Predicted Momentum Distribution", fontsize=14)
    plt.grid(ls="--", alpha=0.3)
    
    plt.tight_layout()
    plt.savefig(f"{output_dir}/momentum_comparison.png", dpi=300, bbox_inches="tight")
    plt.close()

    # ===================================================================
    # 图2: 顶点位置真实值与预测值分布对比
    # ===================================================================
    plt.figure(figsize=(14, 6))
    
    # 子图1: 真实顶点位置分布
    plt.subplot(1, 2, 1)
    plt.hist(merged_df["vr_truth"], bins=100, color="royalblue", alpha=0.8, edgecolor="black")
    plt.xlabel("vr_truth [cm]", fontsize=12)
    plt.ylabel("Counts", fontsize=12)
    plt.title("True Vertex Position Distribution", fontsize=14)
    plt.grid(ls="--", alpha=0.3)
    
    # 子图2: 预测顶点位置分布
    plt.subplot(1, 2, 2)
    plt.hist(merged_df["vr_inference"], bins=100, color="forestgreen", alpha=0.8, edgecolor="black")
    plt.xlabel("vr_inference [cm]", fontsize=12)
    plt.ylabel("Counts", fontsize=12)
    plt.title("Predicted Vertex Position Distribution", fontsize=14)
    plt.grid(ls="--", alpha=0.3)
    
    plt.tight_layout()
    plt.savefig(f"{output_dir}/vertex_comparison.png", dpi=300, bbox_inches="tight")
    plt.close()

    # ===================================================================
    # 图3: 动量误差和顶点位置误差分布
    # ===================================================================
    plt.figure(figsize=(14, 6))
    
    # 子图1: 动量误差分布
    plt.subplot(1, 2, 1)
    plt.hist(merged_df["delta_p"], bins=100, color="coral", alpha=0.8, edgecolor="black")
    plt.xlabel("Δp (Predicted - True) [GeV/c]", fontsize=12)
    plt.ylabel("Counts", fontsize=12)
    plt.title("p", fontsize=14)
    plt.grid(ls="--", alpha=0.3)
    
    # 子图2: 顶点位置误差分布
    plt.subplot(1, 2, 2)
    plt.hist(merged_df["delta_vr"], bins=100, color="purple", alpha=0.8, edgecolor="black")
    plt.xlabel("Δvr (Predicted - True) [cm]", fontsize=12)
    plt.ylabel("Counts", fontsize=12)
    plt.title("vr", fontsize=14)
    plt.grid(ls="--", alpha=0.3)
    
    plt.tight_layout()
    plt.savefig(f"{output_dir}/error_distributions.png", dpi=300, bbox_inches="tight")
    plt.close()

def save_results(merged_df):
    """保存分析结果"""
    merged_df.to_csv(f"{output_dir}/analysis_results.csv", index=False)
    print(f"分析结果已保存至: {output_dir}/analysis_results.csv")

if __name__ == "__main__":
    # 1. 加载原始数据
    print("="*50)
    print("正在加载原始数据...")
    raw_df = load_raw_data(raw_data_dir)
    print(f"总加载事件数: {len(raw_df)}")
    
    # 2. 加载预测数据
    print("\n正在加载预测数据...")
    pred_df = pd.read_csv(pred_file)
    
    # 3. 数据对齐与误差计算
    print("\n正在对齐数据并计算误差...")
    merged_df = align_and_calculate(raw_df, pred_df)
    print(f"有效匹配轨迹数: {len(merged_df)}")
    
    # 4. 保存结果
    print("\n正在保存结果...")
    save_results(merged_df)
    
    # 5. 绘制分布图
    print("\n正在生成误差分布图...")
    plot_distributions(merged_df)
    
    print("\n" + "="*50)
    print(f"分析完成！所有结果保存在: {Path(output_dir).resolve()}")