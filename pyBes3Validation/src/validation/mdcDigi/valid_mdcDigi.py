import os
import pandas as pd
import pybes3 as p3
import uproot
import numpy as np
import awkward as ak
import matplotlib.pyplot as plt
import warnings
import matplotlib
matplotlib.use('Agg')  # 使用无 GUI 的后端



# ------------------------------
# 1. 环境初始化
# ------------------------------
def setup_enviroment():
    p3.wrap_uproot()
    print("环境初始化完成")

# ------------------------------
# 2. 安全打开文件
# ------------------------------
def open_bes_file(file_path):
    """尝试打开文件，处理常见异常"""
    try:
        if not os.path.exists(file_path):
            raise FileNotFoundError(f"文件不存在: {file_path}")
            
        f = p3.open(file_path)  # 自动调用 wrap_uproot()
        print(f"成功打开文件: {file_path}")
        return f
    except Exception as e:
        print(f"文件打开失败: {str(e)}")
        return None

# ------------------------------
# 3. 探索文件结构
# ------------------------------
def explore_file_structure(f):
    """列出文件中的 TTree 和分支结构"""
    print("\n文件中的 TTree 列表:", f.keys())
    
    # 获取事件树
    evt = f["Event"]
    print("\n事件树结构预览:")
    evt.show(name_width=50, typename_width=30)  # 显示前几列
    
    return evt

# ------------------------------
# 4. 提取数据并画直方图
# ------------------------------
def extract_data_and_plot_histogram(f):
    evt = f["Event"]
    
    # 提取 m_timeChannel 和 m_chargeChannel 数据
    m_evt = evt['TDigiEvent/m_mdcDigiCol'].array(entry_stop=100, library="ak")
    m_evt.fields  # 查看字段名
    m_timeChannel = m_evt.m_timeChannel
    m_chargeChannel = m_evt.m_chargeChannel
    
   # 使用 ak.flatten() 来展平数组
    m_timeChannel = ak.flatten(m_timeChannel)
    m_chargeChannel = ak.flatten(m_chargeChannel)



    # 检查提取的数据
    print(f"m_timeChannel 数据样本: {m_timeChannel}")
    print(f"m_chargeChannel 数据样本: {m_chargeChannel}")

    # 画直方图
    plt.figure(figsize=(12, 5))
    
    

    # m_timeChannel 直方图
    plt.subplot(1, 2, 1)
    plt.hist(ak.to_numpy(m_timeChannel), bins=50, color='skyblue', edgecolor='black')
    plt.title('m_timeChannel histogram')
    plt.xlim(3000, 25000)  # 你可以根据需要调整这个范围
    plt.xlabel('Time Channel')
    plt.ylabel('entries')
    
    

    # m_chargeChannel 直方图
    plt.subplot(1, 2, 2)
    plt.hist(ak.to_numpy(m_chargeChannel), bins=1800, color='salmon', edgecolor='black')
    plt.title('m_chargeChannel histogram')
    plt.xlim(0, 2000)  # 你可以根据需要调整这个范围
    plt.xlabel('Charge Channel')
    plt.ylabel('entries')

    

    # 显示图形
    plt.tight_layout()
    plt.show()
    plt.savefig('./histogram.png') 

# ------------------------------
# 主程序
# ------------------------------
def main():
    setup_enviroment()
    
    # 设置文件路径
    file_path = "../single_11_dq.rtraw"  # 修改为实际文件路径
    
    # 打开文件
    f = open_bes_file(file_path)
    if f:
        # 探索文件结构
        explore_file_structure(f)
        
        # 提取数据并画直方图
        extract_data_and_plot_histogram(f)

# ------------------------------
# 使用 __name__ == "__main__": 来确保主程序只有在直接运行时才会执行
# ------------------------------
if __name__ == "__main__":
    main()
