# -*- coding: utf-8 -*-
import os
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
from scipy.optimize import curve_fit
from math import cos, sin, atan2, fmod, sqrt, fabs, pi
import warnings

# 设置Matplotlib缓存目录
os.environ['MPLCONFIGDIR'] = '/tmp/matplotlib'

# 配置多线程环境
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"

CONFIG = {
    "raw_data_dir": "/afs/ihep.ac.cn/users/l/lyqian1220/sharefs/files/csv/10w_test_decay/mcPar/p11/",
    "pred_file": "/afs/ihep.ac.cn/users/l/lyqian1220/hpcfs/besgnn/results/single_10w_decay/p11_results.csv",
    "output_dir": "./resolution_png/single_10w_decay/p11/",
    "B_field": -1.0,          # Tesla
    "min_pT": 1e-3,          # GeV/c
    "max_pT": 1e3,
    "charge_cutoff": 0.5
}


class Helix:
    def __init__(self, position, momentum, charge, B_field):
        self.pivot = np.array(position)
        self.a = np.zeros(5)
        self.Ea = np.zeros((5, 5))
        self.matrix_valid = False
        self.B_field = B_field
        self.update_parameters(position, momentum, charge)
        self.update_cache()

    def update_parameters(self, position, momentum, charge):
        self.pivot = np.array(position)
        perp = np.hypot(momentum[0], momentum[1])  # 横向动量
        if perp != 0.0:
            self.a[0] = 0.0  # dr
            self.a[1] = self.fmod(atan2(-momentum[0], momentum[1]) + (pi * 4), (pi * 2))  # phi0
            self.a[3] = 0.0  # dz
            self.a[2] = charge / perp  # kappa
            self.a[4] = momentum[2] / perp  # tanlambda
        else:
            self.a[0] = 0.0
            self.a[1] = 0.0
            self.a[2] = charge * np.inf
            self.a[3] = 0.0  # dz
            self.a[4] = np.inf if momentum[2] >= 0 else -np.inf
        self.update_cache()
        # 添加动量幅值检查
        momentum_norm = np.linalg.norm(momentum)
        if momentum_norm < 1e-10:  # 接近零动量处理
            self.a = np.array([0.0, 0.0, np.inf, 0.0, np.inf])
            self.update_cache()
            return

    def update_cache(self):
        self.ac = self.a.copy()
        self.cp = cos(self.ac[1])
        self.sp = sin(self.ac[1])
        alpha = -333.564

        if self.ac[2] != 0.0:
            self.pt = 1.0 / self.ac[2]
            self.r = alpha / self.ac[2]
        else:
            self.pt = np.inf
            self.r = np.inf

        # 计算螺旋中心点 (xc, yc)
        xc = self.pivot[0] + (self.ac[0] + self.r) * self.cp
        yc = self.pivot[1] + (self.ac[0] + self.r) * self.sp
        self.center = np.array([xc, yc, 0.0])

        if not np.isinf(self.ac[4]):
            self.cos_theta = self.ac[4] / np.sqrt(self.ac[4]**2 + 1.0)
        else:
            self.cos_theta = 0.0

    def pivot_to_origin(self):
        new_pivot = np.array([0.0, 0.0, 0.0])
        return self.update_pivot(new_pivot)

    def update_pivot(self, new_pivot):
        dr = self.ac[0]
        phi0 = self.ac[1]
        kappa = self.ac[2]
        dz = self.ac[3]
        tanlambda = self.ac[4]

        # 计算螺旋中心点
        rdr = dr + self.r
        phi = self.fmod(phi0 + (pi * 4), (pi * 2))
        csf0 = cos(phi)
        snf0_val = (1.0 - csf0) * (1.0 + csf0)
        snf0 = sqrt(snf0_val if snf0_val > 0.0 else 0.0)
        if phi > pi:
            snf0 = -snf0

        xc = self.pivot[0] + rdr * csf0
        yc = self.pivot[1] + rdr * snf0

        csf, snf = 1.0, 0.0
        if self.r != 0.0:
            csf = (xc - new_pivot[0]) / self.r
            snf = (yc - new_pivot[1]) / self.r
            norm = sqrt(csf**2 + snf**2)
            if norm != 0.0:
                csf /= norm
                snf /= norm
                phi = atan2(snf, csf)
            else:
                csf = 1.0
                snf = 0.0
                phi = 0.0
        else:
            csf = 1.0
            snf = 0.0
            phi = 0.0


        phid = self.fmod(phi - phi0 + (pi * 8), (pi * 2))
        if phid > pi:
            phid -= pi * 2

        # 更新参数
        drp = (self.pivot[0] + dr * csf0 + self.r * (csf0 - csf) - new_pivot[0]) * csf + \
              (self.pivot[1] + dr * snf0 + self.r * (snf0 - snf) - new_pivot[1]) * snf
        dzp = self.pivot[2] + dz - self.r * tanlambda * phid - new_pivot[2]

        ap = np.zeros(5)
        ap[0] = drp
        ap[1] = self.fmod(phi + (pi * 4), (pi * 2))
        ap[2] = kappa
        ap[3] = dzp
        ap[4] = tanlambda

        # 更新内部状态
        self.a = ap
        self.pivot = new_pivot
        self.update_cache()

        return self.a

    def fmod(self, x, y):
        return x - y * np.floor(x / y)

class DataProcessor:
    @staticmethod
    def load_and_merge():
        """通过原始数据的 event/particleProperty 关联预测数据的 t_event/t_particle"""
        # 加载原始数据
        raw_files = sorted(Path(CONFIG["raw_data_dir"]).glob("*.csv"))
        if not raw_files:
            raise FileNotFoundError(f"原始数据目录为空: {CONFIG['raw_data_dir']}")
        raw_df = pd.concat([pd.read_csv(f) for f in raw_files])

        # 加载预测数据
        pred_df = pd.read_csv(CONFIG["pred_file"])

        # 验证列存在性
        required_raw_cols = ["event", "particleProperty"]
        required_pred_cols = ["t_event", "t_particle"]
        DataProcessor._validate_columns(raw_df, required_raw_cols)
        DataProcessor._validate_columns(pred_df, required_pred_cols)

        # 统一键格式（处理科学计数法和小数）
        def preprocess_keys(s):
            return s.astype(str).str.split(r'\.0+$|e\d+', regex=True).str[0]

        raw_df["event"] = preprocess_keys(raw_df["event"])
        raw_df["particleProperty"] = preprocess_keys(raw_df["particleProperty"])
        pred_df["t_event"] = preprocess_keys(pred_df["t_event"])
        pred_df["t_particle"] = preprocess_keys(pred_df["t_particle"])

        event_counts = pred_df['event'].value_counts()
        single_events = event_counts[event_counts == 1].index
        single_event_df = pred_df[pred_df['event'].isin(single_events)].copy()
        print("total events:",event_counts)
        print(f"filtered: {len(single_events)} evts, {len(single_event_df)} trks.")

        # 执行合并（不重命名键列）
        merged = pd.merge(
            raw_df,
            single_event_df,
            left_on=["event", ], #"particleProperty"
            right_on=["t_event"], #"t_particle"
            how="inner",
            suffixes=("_raw", "_pred")
        )

        # 验证合并结果
        if merged.empty:
            sample_raw = raw_df[["event", "particleProperty"]].head(3)
            sample_pred = pred_df[["t_event", "t_particle"]].head(3)
            raise ValueError(
                "数据合并失败！示例键值:\n"
                f"原始数据键:\n{sample_raw}\n"
                f"预测数据键:\n{sample_pred}"
            )

        return merged


    @staticmethod
    def _validate_columns(df, required_cols):
        missing = [col for col in required_cols if col not in df.columns]
        if missing:
            raise KeyError(f"缺失必要列: {missing}")

    @staticmethod
    def process_charges(df):
        """电荷处理 (兼容不同粒子类型)"""
        df['truth_charge'] = np.where(
            df['particleProperty'].astype(str).str.contains('11|13'), -1, 1
        )
        df['pred_charge'] = np.where(
            #df['charge'] > CONFIG["charge_cutoff"], 1, -1
            df['t_particle'].astype(str).str.contains('11|13'), -1, 1
        )
        return df

    @staticmethod
    def compute_physics_params(df):
        """物理参数计算"""
        # 动量误差
        for coord in ['x', 'y', 'z']:
            df[f'delta_p{coord}'] = df[f'mom{coord}'] - df[f'initialFourMomentum{coord}']

        # 横向动量
        df['pt_truth'] = np.hypot(df['initialFourMomentumx'], df['initialFourMomentumy'])
        df['pt_pred'] = np.hypot(df['momx'], df['momy'])

        # 总动量
        df['p_truth'] = np.linalg.norm(df[['initialFourMomentumx','initialFourMomentumy','initialFourMomentumz']], axis=1)
        df['p_pred'] = np.linalg.norm(df[['momx','momy','momz']], axis=1)
        return df

    @staticmethod
    def compute_helix_parameters(df):
        """批量计算螺旋线参数"""
        helix_data = []
        for _, row in df.iterrows():
            # 真实参数
            truth_helix = Helix(
                position=(row['initialPositionx'], row['initialPositiony'], row['initialPositionz']),
                momentum=(row['initialFourMomentumx'], row['initialFourMomentumy'], row['initialFourMomentumz']),
                charge=row['truth_charge'],
                B_field=CONFIG["B_field"]
            )
            truth_params = {
                'dr': truth_helix.a[0],
                'phi0': truth_helix.a[1],
                'kappa': truth_helix.a[2],
                'dz': truth_helix.a[3],
                'tanλ': truth_helix.a[4],
                'cosθ': truth_helix.a[4] / np.sqrt(truth_helix.a[4]**2 + 1.0),
            }
            #print("真实参数：",truth_params)
            # 预测参数
            pred_helix = Helix(
                position=(row['posx'], row['posy'], row['posz']),
                momentum=(row['momx'], row['momy'], row['momz']),
                charge=row['pred_charge'],
                B_field=CONFIG["B_field"]
            )
            pred_params = {
                'dr': pred_helix.a[0],
                'phi0': pred_helix.a[1],
                'kappa': pred_helix.a[2],
                'dz': pred_helix.a[3],
                'tanλ': pred_helix.a[4],
                'cosθ': pred_helix.a[4] / np.sqrt(pred_helix.a[4]**2 + 1.0),
            }
            #print("预测参数：",pred_params)

            # 更新参考点到原点后的参数
            truth_helix.pivot_to_origin()
            updated_truth_params = {
                'dr': truth_helix.a[0],
                'phi0': truth_helix.a[1],
                'kappa': truth_helix.a[2],
                'dz': truth_helix.a[3],
                'tanλ': truth_helix.a[4],
                'cosθ': truth_helix.cos_theta
            }
            #print("更新到原点的真实参数：",updated_truth_params)
            pred_helix.pivot_to_origin()
            updated_pred_params = {
                'dr': pred_helix.a[0],
                'phi0': pred_helix.a[1],
                'kappa': pred_helix.a[2],
                'dz': pred_helix.a[3],
                'tanλ': pred_helix.a[4],
                'cosθ': pred_helix.cos_theta
            }
            #print("更新到原点的预测参数：",updated_pred_params)
            helix_data.append({
                **{f'truth_{k}':v for k,v in truth_params.items()},
                **{f'pred_{k}':v for k,v in pred_params.items()},
                **{f'updated_truth_{k}':v for k,v in updated_truth_params.items()},
                **{f'updated_pred_{k}':v for k,v in updated_pred_params.items()}
            })

        return pd.concat([df, pd.DataFrame(helix_data)], axis=1)


class ResultVisualizer:
    @staticmethod
    def plot_parameter_comparison(df, param_config, output_dir):
        """生成参数对比图（修改后的叠加版本）"""
        plt.figure(figsize=(12, 6))

        # 叠加分布图 -----------------------------------------------
        ax1 = plt.subplot(1, 2, 1)

        # 获取配置或使用默认值
        hist_bins = param_config.get('hist_bins', 100)
        hist_range = param_config.get('hist_bin_range', None)
        # 数据预处理（处理无穷值和空值）
        truth_data = df[param_config['truth']].replace([np.inf, -np.inf], np.nan).dropna()
        pred_data = df[param_config['pred']].replace([np.inf, -np.inf], np.nan).dropna()

         # 自动计算或使用自定义范围
        if hist_range:
            bins = np.linspace(hist_range[0], hist_range[1], hist_bins)

        else:
            combined = pd.concat([truth_data, pred_data])
            x_min = combined.min() if not combined.empty else 0
            x_max = combined.max() if not combined.empty else 1
            bins = np.linspace(x_min, x_max, hist_bins)


        # 真实值保持原始直方图样式
        ax1.hist(truth_data,
                bins=bins,
                color='#7FABD1',
                alpha=0.7,

                label='Truth')

        # 预测值改为无填充直方图
        ax1.hist(pred_data,
                bins=bins,
                histtype='step',      # 设置为线框模式
                edgecolor='#963B79',  # 保持原KDE颜色
                linewidth=2,

                label='Predicted')

        # 设置坐标轴范围
        if 'xlim' in param_config:
            ax1.set_xlim(param_config['xlim'])
        if 'ylim' in param_config:
            ax1.set_ylim(param_config['ylim'])

        ax1.set_xlabel(param_config['name'])
        ax1.grid(True, linestyle='--', alpha=0.3)
        ax1.legend(fontsize=15, loc="upper right")
        # 设置坐标轴范围
        if 'xlim' in param_config:
            ax1.set_xlim(param_config['xlim'])
        ax1.set_ylim(0, None)  # 自动调整y轴上限
        ax1.set_ylabel("Tracks", fontsize=20)
        #plt.title(f"physics", fontsize=20)
        ax1.set_xlabel(param_config['name'],fontsize=20)
        ax1.grid(True, linestyle=':', alpha=0.5)
        ax1.legend(fontsize=15,loc="upper right")

        # 误差分布图 -----------------------------------------------
        ax2 = plt.subplot(1, 2, 2)
        delta = df[param_config['pred']] - df[param_config['truth']] #have deleted no matched particle
        valid_delta = delta.replace([np.inf, -np.inf], np.nan).dropna()
        print("delta:",len(delta))
        print("valid delta:",len(valid_delta))

        # 获取误差图配置
        delta_bins = param_config.get('delta_bins', 100)
        delta_range = param_config.get('delta_bin_range', None)

        underflow_count = 0
        overflow_count = 0

        if delta_range is not None:
            underflow_count = (valid_delta < delta_range[0]).sum()
            overflow_count = (valid_delta > delta_range[1]).sum()


        # 绘制误差直方图
        n, bins, _ = ax2.hist(valid_delta,
                             bins=delta_bins,
                             color='#BED0F9',
                             alpha=0.7)

        bin_width = np.diff(bins)[0]

        # 高斯拟合（保持原样）
        try:
            bin_centers = (bins[:-1] + bins[1:])/2
            popt, pcov = curve_fit(lambda x,a,mu,sig: a*np.exp(-(x-mu)**2/(2*sig**2)),
                              bin_centers, n, p0=[n.max(), np.mean(valid_delta), np.std(valid_delta)])

            # 提取参数误差 (新增)
            perr = np.sqrt(np.diag(pcov)) if pcov is not None else [np.nan]*3
            mu_err = perr[1]  # μ的误差
            sigma_err = perr[2]  # σ的误差


            # 计算MAE（新增）
            mae = np.mean(np.abs(valid_delta))

            # 计算总有效数据（含溢出）
            total_valid = len(valid_delta)

            # 生成统计文本
            stats_lines = [
                f'Entries: {total_valid}',
                f'Underflow: {underflow_count}',
                f'Overflow: {overflow_count}',
                '-'*20,  # 分隔线
                f'μ = {popt[1]:.2f} ± {mu_err:.2f}',          # 改为两位小数
                f'σ = {popt[2]:.2f} ± {sigma_err:.2f}',          # 改为两位小数
                f'MAE = {mae:.2f}',            # 新增MAE指标
            ]
            stats_text = '\n'.join(stats_lines)

            x_fit = np.linspace(bins[0], bins[-1], 500)
            ax2.plot(x_fit, popt[0]*np.exp(-(x_fit-popt[1])**2/(2*popt[2]**2)),
                    'k-', label=stats_text)
            ax2.legend(loc='upper right',fontsize=15,handlelength=0)
        except (RuntimeWarning, Exception):
            print(f"曲线拟合失败 ({param_config['name']}), 跳过拟合。")


        # 设置误差图坐标范围
        if 'delta_xlim' in param_config:
            ax2.set_xlim(param_config['delta_xlim'])
        if 'delta_ylim' in param_config:
            ax2.set_ylim(param_config['delta_ylim'])

        ax2.set_xlabel(f"{param_config['label']}", fontsize=20)
        # plt.ylabel("Tracks", fontsize=20)
        ax2.set_ylabel(f"Tracks / ({bin_width:.2f})", fontsize=20)
        #plt.title(f"physics", fontsize=20)
        ax2.grid(True, linestyle='--', alpha=0.3)
        plt.tight_layout()
        plt.savefig(f"{output_dir}/{param_config['name']}_analysis.png", dpi=150, bbox_inches='tight')
        plt.close()

    @classmethod
    def generate_all_plots(cls, df, output_dir):
        """生成全套分析图"""
        Path(output_dir).mkdir(parents=True, exist_ok=True)

        # 定义参数配置（添加坐标范围参数）
        params = [
            {'name': '$p_{x,origin}$', 'label': '$p_{x,pred,origin} - p_{x,truth,origin}$[GeV/c] ',
             'truth': 'initialFourMomentumx', 'pred': 'momx',
             'hist_bins':100, 'delta_bins':100,'hist_bin_range': (-5, 5), 'delta_bin_range': (-1, 1),
             'xlim': (-2, 2), 'delta_xlim': (-0.5, 0.5)},

            {'name': '$p_{y,origin}$', 'label': '$p_{y,pred,origin} - p_{y,truth,origin}$[GeV/c]',
             'truth': 'initialFourMomentumy', 'pred': 'momy',
             'hist_bins':100, 'delta_bins':100,'hist_bin_range': (-5, 5), 'delta_bin_range': (-1, 1),
             'xlim': (-2, 2), 'delta_xlim': (-0.5, 0.5)},

            {'name': '$p_{z,origin}$', 'label': '$p_{z,pred, origin} - p_{z,truth,origin}$[GeV/c]',
             'truth': 'initialFourMomentumz', 'pred': 'momz',
             'hist_bins':100, 'delta_bins':100,'hist_bin_range': (-5, 5), 'delta_bin_range': (-1, 1),
             'xlim': (-5,5), 'delta_xlim': (-0.5, 0.5)},

            {'name': '$p_{t,origin}$', 'label': '$p_{t,pred,origin} - p_{t,truth,origin}$[GeV/c]',
             'truth': 'pt_truth', 'pred': 'pt_pred',
             'hist_bins':100, 'delta_bins':100,'hist_bin_range': (-0.25, 2), 'delta_bin_range': (-0.5, 0.5),
             'xlim': (-0.25, 2), 'delta_xlim': (-0.5, 0.5)},

            {'name': '$p_{origin}$', 'label': 'Total $p_{pred,origin} - p_{truth,origin}$[GeV/c]',
             'truth': 'p_truth', 'pred': 'p_pred',
             'delta_xlim': (-1, 1),'hist_bins':100, 'delta_bins':400,'hist_bin_range': (-0.25, 5), 'delta_bin_range': (-0.5, 0.5),
             'xlim': (-0.25, 5), 'delta_xlim': (-0.5, 0.5)},



            # 添加更新后的参数
            {'name': '$d_{r,origin}$', 'label': '$d_{r,pred,origin} - d_{r,truth,origin}$ [cm]',
             'truth': 'updated_truth_dr', 'pred': 'updated_pred_dr','hist_bins':100, 'delta_bins':80,'hist_bin_range': (-0.5, 0.5), 'delta_bin_range': (-0.5, 0.5),
             'xlim': (-0.5, 0.5), 'delta_xlim': (-0.5, 0.5)},

            {'name': '$φ_{0,origin}$', 'label': '$φ_{0,pred,origin} - φ_{0,truth,origin}$ [rad]',
             'truth': 'updated_truth_phi0', 'pred': 'updated_pred_phi0','hist_bins':100, 'delta_bins':500,'hist_bin_range': (-0.5, 6.5), 'delta_bin_range': (-1, 1),
             'xlim': (-0.5, 6.5), 'delta_xlim': (-1, 1)},

            {'name': '$kappa_{origin}$', 'label': 'kappa_{pred,origin} - kappa_{truth,origin} [GeV⁻¹]',
             'truth': 'updated_truth_kappa', 'pred': 'updated_pred_kappa',
             'xlim': (-25, 0), 'delta_xlim': (-1, 1),'hist_bins':300, 'delta_bins':5000,'hist_bin_range': (-25, 0), 'delta_bin_range': (-1, 1)},

            {'name': '$d_{z,origin}$', 'label': '$d_{z,pred,origin} - d_{z,truth,origin}$ [cm]',
             'truth': 'updated_truth_dz', 'pred': 'updated_pred_dz','hist_bins':100, 'delta_bins':100,'hist_bin_range': (-2, 2), 'delta_bin_range': (-2, 2),
             'xlim': (-2, 2), 'delta_xlim': (-2, 2)},

            {'name': '$tanλ_{origin}$', 'label': '$tanλ_{pred,origin} - tanλ_{truth,origin}$',
             'truth': 'updated_truth_tanλ', 'pred': 'updated_pred_tanλ','hist_bins':300, 'delta_bins':300,'hist_bin_range': (-5, 5), 'delta_bin_range': (-1, 1),
             'xlim': (-5, 5), 'delta_xlim': (-0.6, 0.6)},
            # 新增cosθ参数配置
            {'name': '$cosθ_{origin}$', 'label': '$cosθ_{pred,origin} - cosθ_{truth,origin}$','truth': 'updated_truth_cosθ',
             'pred': 'updated_pred_cosθ','hist_bins': 100,'delta_bins': 500,'hist_bin_range': (-1, 1),'delta_bin_range': (-0.2, 0.2),'xlim': (-1, 1),'delta_xlim': (-0.2, 0.2)}
        ]

        # 生成所有图表
        for param in params:
            cls.plot_parameter_comparison(df, param, output_dir)

def parse_arguments():
    """命令行参数解析（修正版本）"""
    import argparse
    parser = argparse.ArgumentParser(description='高能物理数据分析工具',
                                    formatter_class=argparse.ArgumentDefaultsHelpFormatter)

    # 输入输出配置
    parser.add_argument('--raw_data_dir', type=str, default="/afs/ihep.ac.cn/users/l/lyqian1220/sharefs/dataset/single_dataset_new/origin/test/mcPar/p11",
                      help='原始数据目录路径，包含多个CSV文件')
    parser.add_argument('--pred_file', type=str, default="/afs/ihep.ac.cn/users/l/lyqian1220/hpcfs/besgnn/results_0506/single_dataset_new1/p11_results_1.csv",
                      help='预测结果文件路径')
    parser.add_argument('--output_dir', type=str, default="./0506/single_dataset_new1_1",
                      help='分析结果输出目录')

    # 物理参数
    parser.add_argument('--B_field', type=float, default=-1.0,
                      help='磁场强度（Tesla），负值表示方向')
    parser.add_argument('--charge_cutoff', type=float, default=0.5,
                      help='电荷分类阈值 (0.0-1.0)')

    # 过滤器参数
    parser.add_argument('--min_pT', type=float, default=1e-3,
                      help='最小横向动量 (GeV/c)')
    parser.add_argument('--max_pT', type=float, default=1e3,
                      help='最大横向动量 (GeV/c)')

    # 调试模式
    parser.add_argument('--debug', action='store_true',
                      help='启用调试模式，输出详细日志')

    # 解析并验证参数
    args = parser.parse_args()

    # 路径验证
    if not Path(args.raw_data_dir).exists():
        raise FileNotFoundError(f"原始数据目录不存在: {args.raw_data_dir}")
    if not Path(args.pred_file).exists():
        raise FileNotFoundError(f"预测文件不存在: {args.pred_file}")

    # 参数范围验证
    if not (0 <= args.charge_cutoff <= 1):
        raise ValueError("电荷分类阈值必须在0-1之间")
    if args.min_pT >= args.max_pT:
        raise ValueError("最小pT必须小于最大pT")

    return args

# =============================================
# 主程序流程
# =============================================
if __name__ == "__main__":
    try:
        args = parse_arguments()
        CONFIG.update({
            "raw_data_dir": str(Path(args.raw_data_dir).resolve()),
            "pred_file": str(Path(args.pred_file).resolve()),
            "output_dir": str(Path(args.output_dir).resolve()),
            "B_field": args.B_field,
            "charge_cutoff": args.charge_cutoff,
            "min_pT": args.min_pT,
            "max_pT": args.max_pT
        })

        # 确保输出目录存在
        Path(CONFIG["output_dir"]).mkdir(parents=True, exist_ok=True)

        # 数据流水线
        df = DataProcessor.load_and_merge()
        df = DataProcessor.process_charges(df)
        df = DataProcessor.compute_physics_params(df)
        df = DataProcessor.compute_helix_parameters(df)

        # 数据过滤
        df = df[
            (df['pt_truth'] > CONFIG["min_pT"]) &
            (df['pt_truth'] < CONFIG["max_pT"]) &
            (df['pt_pred'] > CONFIG["min_pT"])
        ].copy()

        # 结果输出
        ResultVisualizer.generate_all_plots(df, CONFIG["output_dir"])
        df.to_csv(f"{CONFIG['output_dir']}/experiment_analysis.csv", index=False)
        print(f"分析成功！结果保存至: {Path(CONFIG['output_dir']).resolve()}")

    except Exception as e:
        print(f"运行失败: {str(e)}")
        if 'args' in locals() and args.debug:
            import traceback
            traceback.print_exc()
        raise



#==========================================================================================================
#python script_name.py --raw_data_dir ./experiment_data/ --pred_file latest_predictions.csv --output_dir ./experiment_analysis/
#==========================================================================================================
