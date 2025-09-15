import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

# 配置参数
file_path = 'p11_hits_1w_withtruth.csv'  # 可根据需要修改
chunk_size = 50000  # 分块大小
columns_to_read = ['p_lr_ambig', 't_lr_ambig', 't_particle']

all_pred = []
all_true = []
total_rows = 0
chunk_count = 0

print(f'开始分块读取CSV文件，每块 {chunk_size} 行...')

for chunk in pd.read_csv(file_path, chunksize=chunk_size, usecols=columns_to_read):
    # 只保留t_particle != 0的数据
    chunk = chunk[chunk['t_particle'] != 0]
    chunk_count += 1
    current_chunk_size = len(chunk)
    total_rows += current_chunk_size

    # 处理预测值
    pred_chunk = np.where(chunk['p_lr_ambig'] > 0.5, 1, 0)
    # 处理真值
    true_chunk = chunk['t_lr_ambig'].replace(-1, 0).values

    all_pred.extend(pred_chunk)
    all_true.extend(true_chunk)

    print(f'已处理块 {chunk_count}，当前块大小: {current_chunk_size}，累积总行数: {total_rows}')

# 转为numpy数组
pred_values = np.array(all_pred)
true_values = np.array(all_true)

# 计算统计信息
def print_statistics(pred_data, true_data, name, var_type):
    print(f"\n{name} 统计信息:")
    print(f"预测值 - 均值: {pred_data.mean():.4f}, 标准差: {pred_data.std():.4f}")
    print(f"真值   - 均值: {true_data.mean():.4f}, 标准差: {true_data.std():.4f}")

    # 计算相关系数
    correlation = np.corrcoef(pred_data, true_data)[0, 1]
    print(f"相关系数: {correlation:.4f}")

    # 计算均方误差
    mse = np.mean((pred_data - true_data) ** 2)
    rmse = np.sqrt(mse)
    print(f"均方根误差 (RMSE): {rmse:.4f}")

    # 根据变量类型添加额外统计信息
    if var_type == 'turn_id':
        # 对于Turn ID，计算准确率
        accuracy = np.mean(pred_data == true_data)
        print(f"Turn ID准确率: {accuracy:.4f} ({accuracy*100:.2f}%)")

        # 显示值的分布
        unique_pred, counts_pred = np.unique(pred_data, return_counts=True)
        unique_true, counts_true = np.unique(true_data, return_counts=True)
        print(f"预测值分布: {dict(zip(unique_pred, counts_pred))}")
        print(f"真值分布: {dict(zip(unique_true, counts_true))}")

    elif var_type == 'lr_ambig':
        # 对于LR Ambiguity，计算准确率和混淆矩阵
        accuracy = np.mean(pred_data == true_data)
        print(f"LR Ambiguity准确率: {accuracy:.4f} ({accuracy*100:.2f}%)")

        # 简单混淆矩阵
        tp = np.sum((pred_data == 1) & (true_data == 1))  # 真正例
        tn = np.sum((pred_data == 0) & (true_data == 0))  # 真负例
        fp = np.sum((pred_data == 1) & (true_data == 0))  # 假正例
        fn = np.sum((pred_data == 0) & (true_data == 1))  # 假负例

        print(f"混淆矩阵: TP={tp}, TN={tn}, FP={fp}, FN={fn}")

        if tp + fn > 0:  # 避免除零
            recall = tp / (tp + fn)
            print(f"召回率 (Recall): {recall:.4f}")
        if tp + fp > 0:  # 避免除零
            precision = tp / (tp + fp)
            print(f"精确率 (Precision): {precision:.4f}")

# 打印统计信息
print_statistics(pred_values, true_values, 'LR Ambiguity', 'lr_ambig')

# 绘制预测值分布
accuracy = np.mean(pred_values == true_values) * 100

plt.figure(figsize=(6, 4))
# bins = [-0.05, 0.05, 0.95, 1.05]
# # 关键优化：手动设置bins，让0和1各占一个bin且相邻
# sns.histplot(
#     pred_values, 
#     bins=bins,  # 手动分bin，精准匹配0和1两个离散值
#     color='blue', 
#     alpha=0.7,
#     edgecolor='black'  # 可选：添加柱子边框，更清晰区分
# )
sns.countplot(
    x=pred_values,  # 直接传入离散分类数据（0和1）
    color='blue', 
    alpha=0.7,
    edgecolor='black',  # 柱子边框，增强清晰度
    width=0.2  # 控制柱子宽度（0-1之间，默认~0.8，0.6更纤细）
)

# 确保x轴仅显示0和1（countplot默认已实现，加此句防异常）
plt.xticks([0, 1], labels=['0', '1'])

# 合理分bin，显示预测值分布细节（如10个bin）
# sns.histplot(pred_values, bins=20, color='blue', alpha=0.7)
plt.xlabel('Predicted LR Ambiguity (0 or 1)')
plt.ylabel('counts', fontsize=11)
plt.text(
    0.96, 0.96, 
    f'Accuracy: {accuracy:.2f} %', 
    verticalalignment='top',
    horizontalalignment='right',
    fontsize=10,
    
    bbox=dict(boxstyle='round', facecolor='lightgray', edgecolor='none', alpha=0.3),
    transform=plt.gca().transAxes  # 关键：使用轴坐标系（0-1范围）
)
plt.tight_layout()
plt.savefig('distribution_lr_ambig_test1.png', dpi=300, bbox_inches='tight')
print("分布图已保存为 'distribution_lr_ambig_test.png'")
plt.show()
