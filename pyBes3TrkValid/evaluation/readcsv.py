import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import sys

# 配置参数 - 选择要分析的变量组
# 可选值: 'fltlen', 'turn_id', 'lr_ambig'
if len(sys.argv) > 1:
    analysis_type = sys.argv[1].lower()
else:
    # 默认分析 Flight Length
    analysis_type = 'fltlen'

# 定义变量组映射
variable_groups = {
    'fltlen': {
        'pred_col': 'p_fltlen',
        'true_col': 't_scaledFltLen',
        'name': 'Flight Length',
        'description': '飞行长度'
    },
    'turn_id': {
        'pred_col': 'p_turn_id',
        'true_col': 't_turn_id',
        'name': 'Turn ID',
        'description': '转向ID'
    },
    'lr_ambig': {
        'pred_col': 'p_lr_ambig',
        'true_col': 't_lr_ambig',
        'name': 'LR Ambiguity',
        'description': '左右模糊度'
    }
}

# 检查参数有效性
if analysis_type not in variable_groups:
    print(f"错误：不支持的分析类型 '{analysis_type}'")
    print(f"支持的类型：{list(variable_groups.keys())}")
    sys.exit(1)

# 获取当前分析组配置
current_group = variable_groups[analysis_type]
print(f"开始分析：{current_group['description']} ({current_group['name']})")

# 读取CSV文件
file_path = 'p11_hits_1w_withtruth.csv'

# 只读取需要的列，减少内存占用
columns_to_read = [current_group['pred_col'], current_group['true_col'], 't_particle']

# 分块处理参数
chunk_size = 50000  # 每块读取5万行
max_chunks = None   # 最大处理块数，None表示处理全部

print(f"开始分块读取CSV文件，每块 {chunk_size} 行...")
print(f"目标列: {columns_to_read}")

# 分块读取并累积数据
all_pred_values = []
all_true_values = []
total_rows = 0
chunk_count = 0

try:
    # 使用pandas的chunksize参数分块读取
    for chunk in pd.read_csv(file_path, chunksize=chunk_size, usecols=columns_to_read):
        chunk = chunk[chunk['t_particle'] != 0]  # 只保留t_particle为0的行
        chunk_count += 1
        current_chunk_size = len(chunk)
        total_rows += current_chunk_size

        # 提取当前块的数据
        pred_chunk = chunk[current_group['pred_col']].values
        true_chunk = chunk[current_group['true_col']].values

        # 累积到总数据中
        all_pred_values.extend(pred_chunk)
        all_true_values.extend(true_chunk)

        print(f"已处理块 {chunk_count}，当前块大小: {current_chunk_size}，累积总行数: {total_rows}")

        # 如果设置了最大块数限制，检查是否达到
        if max_chunks and chunk_count >= max_chunks:
            print(f"已达到最大块数限制 {max_chunks}，停止读取")
            break

except Exception as e:
    print(f"读取过程中出现错误: {e}")
    if total_rows > 0:
        print(f"已成功读取 {total_rows} 行数据，继续处理...")
    else:
        print("未能读取到任何数据，退出程序")
        sys.exit(1)

print(f"数据加载完成，共 {total_rows} 行数据，处理了 {chunk_count} 个数据块")

# 转换为numpy数组以便后续处理
original_pred_values = np.array(all_pred_values)
true_values = np.array(all_true_values)

# 清理内存
del all_pred_values, all_true_values
if analysis_type == 'turn_id':
    # Turn ID应该是大于等于0的整数
    print("对Turn ID预测值进行整数化处理...")
    pred_values = np.maximum(0, np.round(original_pred_values)).astype(int)  # 四舍五入并确保>=0
    print(f"Turn ID预测值范围: {pred_values.min()} ~ {pred_values.max()}")
    print(f"原始预测值范围: [{original_pred_values.min():.4f}, {original_pred_values.max():.4f}]")
    print(f"处理后预测值范围: [{pred_values.min()}, {pred_values.max()}]")

elif analysis_type == 'lr_ambig':
    # LR Ambiguity应该是0或1
    print("对LR Ambiguity预测值进行二值化处理...")
    pred_values = np.where(original_pred_values > 0.5, 1, -1)  # 大于0.5为1，小于等于0.5为-1
    print(f"LR Ambiguity预测值分布: 0的数量={np.sum(pred_values==0)}, 1的数量={np.sum(pred_values==1)}")
    print(f"原始预测值范围: [{original_pred_values.min():.4f}, {original_pred_values.max():.4f}]")
    print(f"处理后预测值: {np.unique(pred_values)}")

else:
    # Flight Length保持原值
    print("Flight Length保持连续值不变")
    pred_values = original_pred_values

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
print_statistics(pred_values, true_values, current_group['name'], analysis_type)

# 设置绘图风格
sns.set_theme(style="whitegrid")
plt.rcParams['font.size'] = 12

# 创建图形窗口 - 根据变量类型显示不同内容
fig, ax = plt.subplots(1, 1, figsize=(10, 6))

# 根据变量类型选择合适的绘图方式
if analysis_type == 'fltlen':
    # 对于飞行长度，显示预测值和真值的差值分布
    error_values = pred_values - true_values

    # 检查差值范围和统计信息
    print(f"\n飞行长度差值检查:")
    print(f"差值范围: [{error_values.min():.4f}, {error_values.max():.4f}]")
    print(f"差值均值: {error_values.mean():.4f}")
    print(f"差值标准差: {error_values.std():.4f}")
    print(f"差值中位数: {np.median(error_values):.4f}")
    print(f"差值绝对值均值: {np.abs(error_values).mean():.4f}")

    # 检查是否有异常值
    q25, q75 = np.percentile(error_values, [25, 75])
    iqr = q75 - q25
    lower_bound = q25 - 1.5 * iqr
    upper_bound = q75 + 1.5 * iqr
    outliers = error_values[(error_values < lower_bound) | (error_values > upper_bound)]
    print(f"异常值数量: {len(outliers)} ({len(outliers)/len(error_values)*100:.2f}%)")
    if len(outliers) > 0:
        print(f"异常值范围: [{outliers.min():.4f}, {outliers.max():.4f}]")

    sns.histplot(error_values, color='green', alpha=0.7, ax=ax)
    ax.set_title(f'{current_group["name"]} Prediction Error Distribution')
    ax.set_xlabel('Prediction Error (Predicted - True)')
    ax.set_ylabel('Frequency')
    ax.axvline(x=0, color='red', linestyle='--', alpha=0.7, label='Perfect Prediction (Error=0)')
    ax.legend()

    # 添加统计信息到图上
    mean_error = error_values.mean()
    std_error = error_values.std()
    median_error = np.median(error_values)
    ax.text(0.02, 0.98, f'Mean Error: {mean_error:.4f}\nStd Error: {std_error:.4f}\nMedian Error: {median_error:.4f}',
            transform=ax.transAxes, verticalalignment='top',
            bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.8))

    # 如果差值范围太大，建议调整显示范围
    if error_values.max() - error_values.min() > 10 * std_error:
        print(f"\n建议：差值范围较大，可能存在极端异常值。")
        print(f"考虑使用 99% 分位数范围进行显示: [{np.percentile(error_values, 0.5):.4f}, {np.percentile(error_values, 99.5):.4f}]")

        # 自动限制显示范围到99%分位数
        lower_limit = np.percentile(error_values, 0.5)
        upper_limit = np.percentile(error_values, 99.5)
        ax.set_xlim(lower_limit, upper_limit)
        print(f"图表已自动限制显示范围到99%分位数区间")

elif analysis_type in ['turn_id', 'lr_ambig']:
    # 对于离散变量，显示原始预测值分布并标注准确率（基于处理后的预测值）

    # 使用原始预测值进行绘图
    if analysis_type == 'turn_id':
        sns.histplot(original_pred_values, color='blue', alpha=0.7, ax=ax)
        ax.set_title(f'Original Predicted {current_group["name"]} Distribution')
        ax.set_xlabel(f'Original Predicted {current_group["name"]}')
        ax.set_ylabel('Frequency')
    else:  # lr_ambig
        sns.histplot(original_pred_values, color='blue', alpha=0.7, ax=ax)
        ax.set_title(f'Original Predicted {current_group["name"]} Distribution')
        ax.set_xlabel(f'Original Predicted {current_group["name"]}')
        ax.set_ylabel('Frequency')

    # 计算并显示准确率（基于处理后的预测值）
    accuracy = np.mean(pred_values == true_values)
    ax.text(0.02, 0.98, f'Accuracy (After Processing): {accuracy:.4f} ({accuracy*100:.2f}%)',
            transform=ax.transAxes, verticalalignment='top',
            bbox=dict(boxstyle='round', facecolor='lightblue', alpha=0.8),
            fontsize=14, fontweight='bold')

    # 添加原始数据统计信息
    mean_orig = original_pred_values.mean()
    std_orig = original_pred_values.std()
    ax.text(0.02, 0.80, f'Original Mean: {mean_orig:.4f}\nOriginal Std: {std_orig:.4f}',
            transform=ax.transAxes, verticalalignment='top',
            bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.8))

# 调整布局
plt.tight_layout()

# 保存图片
output_filename = f'distribution_{analysis_type}_full.png'
plt.savefig(output_filename, dpi=300, bbox_inches='tight')
print(f"\n图片已保存为 '{output_filename}' (基于完整数据集 {total_rows} 行)")

# 显示图形
plt.show()

# 使用说明
print(f"\n使用说明:")
print(f"当前分析类型: {analysis_type} ({current_group['description']})")
print(f"要分析其他变量组，请使用以下命令:")
print(f"python readcsv.py fltlen    # 分析飞行长度")
print(f"python readcsv.py turn_id   # 分析转向ID")
print(f"python readcsv.py lr_ambig  # 分析左右模糊度")
print(f"\n完整数据集处理完成，共处理 {total_rows} 行数据。")
