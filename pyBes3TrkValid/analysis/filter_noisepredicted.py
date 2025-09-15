import pandas as pd
import os

def extract_unique_run_event_from_csv(csv_path, output_save_path=None):
    """
    读取CSV文件，筛选t_trackIndex=0且if_rec=1的数据，提取t_run和t_event并按组合去重
    
    参数：
    csv_path: str - 输入CSV文件的完整路径（必填）
    output_save_path: str - 去重后结果的保存路径（可选，默认不保存）
    
    返回：
    unique_df: DataFrame - 去重后只包含t_run和t_event的数据集
    """
    # -------------------------- 1. 验证文件路径有效性 --------------------------
    if not os.path.exists(csv_path):
        raise FileNotFoundError(f"错误：输入文件不存在！路径：{csv_path}")
    if not csv_path.endswith('.csv'):
        raise ValueError("错误：输入文件必须是CSV格式！")

    # -------------------------- 2. 读取CSV文件 --------------------------
    try:
        df = pd.read_csv(
            csv_path,
            index_col=False,
            encoding_errors='ignore'
        )
        print(f"成功读取文件：{os.path.basename(csv_path)}")
        print(f"原始数据：{len(df)} 行，{len(df.columns)} 列")
    except Exception as e:
        raise RuntimeError(f"读取CSV文件失败！原因：{str(e)}")

    # -------------------------- 3. 验证必要列是否存在 --------------------------
    required_cols = ['t_trackIndex', 'if_rec', 't_run', 't_event']
    missing_cols = [col for col in required_cols if col not in df.columns]
    if missing_cols:
        raise KeyError(f"错误：CSV文件缺少必要列！缺失列：{', '.join(missing_cols)}")

    # -------------------------- 4. 第一步：筛选满足条件的数据（t_trackIndex=0 且 if_rec=1） --------------------------
    filtered_df = df[
        (df['t_trackIndex'] == 0) & 
        (df['if_rec'] == 1)
    ][['t_run', 't_event']]  # 仅保留需要的两列

    print(f"\n筛选后（未去重）：{len(filtered_df)} 行")

    # -------------------------- 5. 第二步：按（t_run, t_event）组合去重 --------------------------
    # drop_duplicates(): 默认保留第一次出现的组合，删除后续重复项
    # subset=['t_run', 't_event']: 指定按这两列的组合去重
    unique_df = filtered_df.drop_duplicates(subset=['t_run', 't_event'], keep='first')
    
    # 重置索引（去重后索引可能不连续，重置为连续整数）
    unique_df = unique_df.reset_index(drop=True)

    # -------------------------- 6. 输出去重结果统计 --------------------------
    duplicate_count = len(filtered_df) - len(unique_df)  # 计算重复的行数
    print(f"去重后：{len(unique_df)} 行")
    print(f"删除重复（t_run, t_event）组合：{duplicate_count} 行")
    print(f"重复率：{duplicate_count/len(filtered_df):.2%}" if len(filtered_df) > 0 else "无数据可去重")
    
    # 预览去重后的数据（前10行）
    if len(unique_df) > 0:
        print(f"\n去重后数据前10行预览：")
        print(unique_df.head(10))
    else:
        print("\n警告：没有找到满足条件且非重复的数据！")

    # -------------------------- 7. 可选：保存去重结果 --------------------------
    if output_save_path is not None and len(unique_df) > 0:
        output_dir = os.path.dirname(output_save_path)
        if not os.path.exists(output_dir):
            os.makedirs(output_dir, exist_ok=True)
        
        unique_df.to_csv(output_save_path, index=False)
        print(f"\n去重结果已保存至：{output_save_path}")

    return unique_df


# -------------------------- 示例：调用函数 --------------------------
if __name__ == "__main__":
    # 请根据你的实际路径修改！
    input_csv_path = "/afs/ihep.ac.cn/users/l/lyqian1220/hpcfs/besgnn_results/results_pipi/ACAT1/p211_new_hits_5H_0p5_0p25.csv"  # 输入CSV路径
    output_csv_path = "./unique_run_event.csv"  # 去重结果保存路径（可选）

    result_unique_df = extract_unique_run_event_from_csv(
        csv_path=input_csv_path,
        output_save_path=output_csv_path  # 不需要保存可删除此参数
    )
