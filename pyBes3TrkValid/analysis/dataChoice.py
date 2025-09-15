import pandas as pd
import os

# 配置路径信息
result_dir = '/afs/ihep.ac.cn/users/l/lyqian1220/hpcfs/besgnn_results/results_pipi/ACAT1/p211_50w/'
source_base_dir = '/sharefs/bes/lyqian1220/dataset/p211_50w_nodecay/test/csv/'
output_dir = '/afs/ihep.ac.cn/users/l/lyqian1220/scratchfs/pyBes3TrkValid/generation/p211FilterByPurity/'

# 创建输出目录（如果不存在）
os.makedirs(output_dir, exist_ok=True)

# 批量处理0-99编号的文件
for num in range(100):
    try:
        # 1. 定义当前编号的文件路径
        result_file = f"{result_dir}par211_results_{num}.csv"
        source_dir = f"{source_base_dir}p{num}/"
        source_file = f"{source_dir}single_pi+_{num}_0.csv"
        output_file = f"{output_dir}p211_high_purity_{num}.csv"
        
        # 2. 读取结果文件并筛选高纯度事例的(t_run, t_event)
        df_res = pd.read_csv(result_file, index_col=False)
        filtered_events = set(
            df_res[(df_res['purity'] >= 0.95) & (df_res['purity'] < 1)][['t_run', 't_event']].itertuples(
                index=False, name=None
            )
        )
        print(f"处理编号 {num}: 筛选出高纯度事例数量 = {len(filtered_events)}")
        
        # 3. 读取对应源文件并匹配事例
        df_source = pd.read_csv(source_file, index_col=False)
        # 注意：源文件中用'run'和'event'，结果文件中用't_run'和't_event'，这里保持对应
        matched_data = df_source[
            df_source[['run', 'event']].apply(tuple, axis=1).isin(filtered_events)
        ]
        
        matched_data.to_csv(output_file, index=False)
        print(f"      已保存 {len(matched_data)} 行匹配数据至 {output_file}")
        
    except Exception as e:
        print(f"处理编号 {num} 时出错: {str(e)}")

print("\n批量处理完成！")
    