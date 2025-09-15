import pandas as pd
import argparse


# 读取原始CSV数据
df_rawData = pd.read_csv("/afs/ihep.ac.cn/users/l/lyqian1220/sharefs/dataset/pipi/test_1w/csv/p211_new/single_pi+_1_0.csv", index_col=False)

# 从txt文件读取目标(run, event)组合
target_pairs = []
with open("/afs/ihep.ac.cn/users/l/lyqian1220/scratchfs/pyBes3TrkValid/generation/unique_run_event.txt", 'r') as f:
    for line in f:
        # 去除空白字符并按逗号分割
        line = line.strip()
        if line:  # 跳过空行
            run_str, event_str = line.split(',')
            # 转换为浮点数（根据实际数据类型调整，也可以是int）
            run = float(run_str)
            event = float(event_str)
            target_pairs.append((run, event))

# 筛选符合条件的数据
conditions = False
for run, event in target_pairs:
    conditions |= (df_rawData['run'] == run) & (df_rawData['event'] == event)

extracted_data = df_rawData[conditions]

# 输出结果
print(f"成功提取 {len(extracted_data)} 行数据:")
# print(extracted_data)
extracted_data.to_csv("rawdata_extracted.csv", index=False)


# 如果需要按(run, event)分组
# grouped_extracted = extracted_data.groupby(['run', 'event'])
