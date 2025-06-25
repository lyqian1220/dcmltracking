# -*- coding: utf-8 -*-
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator

def read_data(filename):
    """读取数据文件，返回各列数据"""
    data = np.loadtxt(filename, skiprows=1)  # 跳过第一行标题
    print(data.head)
    x = data[:, 1]
    y = data[:, 2]
    z = data[:, 3]
    Bx = data[:, 4]
    By = data[:, 5]
    Bz = data[:, 6]
    return x, y, z, Bx, By, Bz

def plot_1d_histogram(Bz):
    """绘制Bz的一维直方图"""
    plt.figure(figsize=(10, 6))
    plt.hist(Bz, bins=50, color='blue', alpha=0.7, edgecolor='black')
    plt.title('1D Histogram of Bz', fontsize=14)
    plt.xlabel('Bz Value', fontsize=12)
    plt.ylabel('Frequency', fontsize=12)
    plt.grid(True, linestyle='--', alpha=0.5)
    plt.tight_layout()
    plt.show()

def plot_2d_histogram_x0(x, y, Bz, x_tolerance=0.01):
    """绘制x=0平面上的Bz二维直方图"""
    # 筛选x≈0的数据点
    mask = np.abs(x) < x_tolerance
    y_filtered = y[mask]
    Bz_filtered = Bz[mask]
    
    if len(y_filtered) == 0:
        print("Warning: No data points found near x=0 plane.")
        return
    
    plt.figure(figsize=(10, 8))
    # 创建2D直方图
    hist, y_edges = np.histogram(y_filtered, weights=Bz_filtered, bins=50)
    counts, _ = np.histogram(y_filtered, bins=y_edges)
    with np.errstate(divide='ignore', invalid='ignore'):
        avg_Bz = hist / counts
    
    # 绘制热图
    plt.scatter(y_filtered, Bz_filtered, c=Bz_filtered, cmap='viridis', alpha=0.6)
    plt.colorbar(label='Bz Value')
    
    #plt.title(f'2D Histogram of Bz at x≈0 plane (|x|<{x_tolerance})', fontsize=14)
    plt.xlabel('y coordinate', fontsize=12)
    plt.ylabel('Bz Value', fontsize=12)
    plt.grid(True, linestyle='--', alpha=0.3)
    plt.tight_layout()
    plt.show()

# 主程序
if __name__ == "__main__":
    filename = 'fieldMap_boss.txt'  # 替换为你的文件名
    
    x, y, z, Bx, By, Bz = read_data(filename)
    
    # 绘制Bz的一维直方图
    plot_1d_histogram(Bz)
    
    # 绘制x=0平面上的Bz二维直方图
    plot_2d_histogram_x0(x, y, Bz, x_tolerance=0.025)  # 调整x_tolerance以获取足够的数据点
        
