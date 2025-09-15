import pandas as pd
import matplotlib.pyplot as plt
import matplotlib as mpl

df = pd.read_csv("/afs/ihep.ac.cn/users/l/lyqian1220/hpcfs/besgnn_results/results_pipi/ACAT1/pm211_results.csv")

purity=df["purity"]
purity_filtered = purity[(purity >= 0.9) & (purity < 1.0)]

plt.figure(figsize=(8, 6))
n, bins, patches = plt.hist(purity_filtered, bins=30, edgecolor='black', alpha=0.7, color='#66b3ff')

# 添加统计信息文本
mean_purity = purity.mean()
median_purity = purity.median()
std_purity = purity.std()

stats_text = f"均值: {mean_purity:.3f}\n中位数: {median_purity:.3f}\n标准差: {std_purity:.3f}"
plt.text(0.95, 0.95, stats_text, transform=plt.gca().transAxes,
         verticalalignment='top', horizontalalignment='right',
         bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))


plt.xlabel('纯度 (Purity)', fontsize=14)
plt.ylabel('计数 (Counts)', fontsize=14)
plt.title('纯度分布直方图', fontsize=16)

# 添加网格线
plt.grid(axis='y', linestyle='--', alpha=0.7)

# 添加均值线
plt.axvline(mean_purity, color='r', linestyle='dashed', linewidth=1.5,
            label=f'均值: {mean_purity:.3f}')
plt.legend()

# 调整布局
plt.tight_layout()

# 可以选择保存图像
plt.savefig('purity_distribution.png', dpi=300, bbox_inches='tight')

# 显示图像
plt.show()