import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

# 配置参数
file_path = 'p11_hits_1w_withtruth.csv'  # 可根据需要修改
chunk_size = 50000  # 分块大小
columns_to_read = ['p_fltlen', 't_scaledFltLen', 't_particle']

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

    # 预测值和真值
    pred_chunk = chunk['p_fltlen'].values
    true_chunk = chunk['t_scaledFltLen'].values

    all_pred.extend(pred_chunk)
    all_true.extend(true_chunk)

    print(f'已处理块 {chunk_count}，当前块大小: {current_chunk_size}，累积总行数: {total_rows}')

# 转为numpy数组
pred_values = np.array(all_pred)
true_values = np.array(all_true)

# 计算差值
error_values = (pred_values - true_values)/true_values

# 剔除异常值（使用1.5倍IQR原则）
# q25, q75 = np.percentile(error_values, [25, 75])
# iqr = q75 - q25
# lower_bound = q25 - 1.5 * iqr
# upper_bound = q75 + 1.5 * iqr
filtered_errors = error_values[(error_values >= -0.5) & (error_values <= 0.5)]
data_min = error_values.min()
data_max = error_values.max()

# 统计信息（仅正常范围）
mean_error = filtered_errors.mean()
std_error = filtered_errors.std()
median_error = np.median(filtered_errors)
abs_mean_error = np.abs(filtered_errors).mean()

print(f"\n飞行长度差值统计（已剔除异常值）:")
print(f"差值范围: [{data_min:.4f}, {data_max:.4f}]")
print(f"差值均值: {mean_error:.4f}")
print(f"差值标准差: {std_error:.4f}")
print(f"差值中位数: {median_error:.4f}")
print(f"差值绝对值均值: {abs_mean_error:.4f}")
# print(f"异常值数量: {len(error_values) - len(filtered_errors)} ({(len(error_values) - len(filtered_errors))/len(error_values)*100:.2f}%)")

# 绘图（仅正常范围）：不填充，使用step风格
plt.figure(figsize=(4, 3))
sns.histplot(
    error_values, 
    bins=100, 
    binrange=(-0.5, 0.5),
    color=(45/255, 64/255, 105/255), 
    alpha=0.9,
    fill=False,  # 不填充
    element='step'  # 使用step风格绘制
)
plt.title('Normalized Flight Length Error Distribution', fontsize=8)
plt.xlabel('Normalized Flight Length (Pred - Truth)/Truth', fontsize=8)
plt.ylabel('counts', fontsize=8)
plt.xlim(-0.5, 0.5)
plt.xticks(fontsize=8)
plt.yticks(fontsize=8)

plt.text(
    0.96,  # x坐标：靠近右侧
    0.96,  # y坐标：靠近顶部
    f'Mean: {mean_error:.4f}\nStd: {std_error:.4f}',
    transform=plt.gca().transAxes,
    verticalalignment='top',
    horizontalalignment='right',
    fontsize=8,
    bbox=dict(boxstyle='round', facecolor='lightgray', alpha=0.1)
)
plt.tight_layout()
plt.savefig('distribution_fltlen_test1.png', dpi=300, bbox_inches='tight')
print("\n分布图已保存为 'distribution_fltlen_test.png'（已剔除异常值）")
plt.show()
