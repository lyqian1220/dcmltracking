import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

# 读取并筛选数据
df = pd.read_csv(
    "/afs/ihep.ac.cn/users/l/lyqian1220/scratchfs/pyBes3TrkValid/evaluation/p11_hits_1w_withtruth_test.csv",
    index_col=False
)
# 获取event=0且if_rec=1的t_scaledFltLen，保留原始顺序
data = df[(df['event'] == 0) & (df['if_rec'] == 1)]['t_scaledFltLen'].dropna()
n = len(data)

# 设置画布
plt.figure(figsize=(4, 3))

# 按原始顺序绘制散点图，颜色表示数值大小（浅→深对应值从小到大）
scatter = plt.scatter(
    range(n),  # x轴：原始索引（保留数据顺序）
    data,      # y轴：原始数值
    c=data,    # 颜色由数值大小决定
    cmap='Blues', 
    alpha=0.8, 
    edgecolor='k',
    s=50  # 点的大小
)

# 添加连线，更清晰展示数值变化趋势
plt.plot(range(n), data, color='gray', linestyle='-', linewidth=1, alpha=0.6)

# 添加颜色条说明数值与颜色的对应关系
plt.colorbar(scatter)

# 设置标签和标题
plt.xlabel('Index (Original Order)', fontsize=12)
plt.ylabel('scaled Flight Length', fontsize=12)
# plt.title('scaled Flight Length in Event 0 (if_rec=1) - Original Order', fontsize=14)

# 添加网格线
plt.grid(linestyle='--', alpha=0.7)

# 调整布局并保存
plt.tight_layout()
plt.savefig('fltlen_original_order.png', dpi=300, bbox_inches='tight')
plt.show()
