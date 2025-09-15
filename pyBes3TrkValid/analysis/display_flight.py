import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import argparse
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Circle
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize, LinearSegmentedColormap

def calculate_track_parameters(cond):
    """Calculate the center and radius of the track"""
    pt = np.sqrt(cond['p_momx']**2 + cond['p_momy']** 2)
    r = pt * 333.564 / 100  # Convert to meters
    sign = 1 if cond['p_charge'] >= 0.5 else -1
    angle = np.arctan2(cond['p_momy'], cond['p_momx'])
    cx = cond['t_middle_x'] - r * np.cos(angle - sign * np.pi/2)
    cy = cond['t_middle_y'] - r * np.sin(angle - sign * np.pi/2)
    return pt, r, sign, cx, cy

def visualize_tracks(args):
    """Core visualization with custom color gradient"""
    df_predHits = pd.read_csv(args.predHits, index_col=False)
    grouped_predHits = df_predHits.groupby(['event'])
    
    # 定义自定义色表：从浅珊瑚色(225/255, 128/255, 96/255)渐变到深蓝色(45/255, 64/255, 105/255)
    start_color = (225/255, 128/255, 96/255)  # 浅珊瑚色（小值）
    end_color = (45/255, 64/255, 105/255)     # 深蓝色（大值）
    colors = [(0.0, start_color), (1.0, end_color)]
    custom_cmap = LinearSegmentedColormap.from_list("CoralToBlue", colors)
    
    mode = args.mode.lower()
    print(f"Visualization mode: {mode}")
    max_possible_events = len(grouped_predHits)
    
    if args.max_events > max_possible_events:
        print(f"Reached maximum event limit: {max_possible_events}. Stopping.")
        args.max_events = max_possible_events

    with PdfPages(args.output) as pdf:
        for event_num, (event_id, p_event_data) in enumerate(grouped_predHits):
            if event_num >= args.max_events:
                break
            print(f"Processing event: {event_id}")

            fig, ax = plt.subplots(figsize=(10, 10), dpi=300)
            ax.add_patch(Circle((0,0), 0.81, fill=False, linestyle='-', alpha=0.5, color='gray'))
                        
            # 筛选信号点
            base_cond = (p_event_data['t_trackIndex'] == 1) & (p_event_data['if_rec'] == 1)
            signal_reco = p_event_data[base_cond]
            
            if not signal_reco.empty:
                # 事例内归一化
                flt_len = signal_reco['t_scaledFltLen'].values
                event_min_flt = np.min(flt_len)
                event_max_flt = np.max(flt_len)
                
                if event_max_flt != event_min_flt:
                    norm_flt = (flt_len - event_min_flt) / (event_max_flt - event_min_flt)
                else:
                    norm_flt = np.ones_like(flt_len) * 0.5
                
                # 从浅珊瑚色渐变到深蓝色
                face_colors = [
                    (
                        # 红色通道：从225/255渐变到45/255
                        start_color[0] + (end_color[0] - start_color[0]) * alpha,
                        # 绿色通道：从128/255渐变到64/255
                        start_color[1] + (end_color[1] - start_color[1]) * alpha,
                        # 蓝色通道：从96/255渐变到105/255
                        start_color[2] + (end_color[2] - start_color[2]) * alpha,
                        0.9  # 透明度
                    ) 
                    for alpha in norm_flt
                ]
                
                # 绘制信号点
                ax.scatter(
                    signal_reco['t_middle_x'], signal_reco['t_middle_y'],
                    color=face_colors,
                    marker='o', 
                    s=24,
                    label='Signal', 
                    zorder=5
                )
                
                # 使用自定义色表，确保colorbar与点颜色一致
                cbar = fig.colorbar(
                    ScalarMappable(
                        norm=Normalize(vmin=event_min_flt, vmax=event_max_flt),
                        cmap=custom_cmap
                    ), 
                    ax=ax, 
                    orientation='vertical',
                    fraction=0.02,
                    shrink=0.5,
                    pad=0.05
                )
                cbar.set_label(f't_scaledFltLen (Range: {event_min_flt:.2f} to {event_max_flt:.2f})', fontsize=10)
                cbar.ax.tick_params(labelsize=8)
            
            # 绘制噪声点
            noise_points = p_event_data[p_event_data['t_trackIndex'] == 0]
            if not noise_points.empty:
                ax.scatter(
                    noise_points['t_middle_x'], noise_points['t_middle_y'],
                    color='gray', marker='o', s=5, label='Noise', alpha=1, zorder=0
                )

            # 图表属性
            title_suffix = "Flight Length (Per Event Norm: Coral→Blue)"
            ax.set(
                xlim=(-0.81, 0.81), 
                ylim=(-0.81, 0.81),
                xlabel='X (m)', 
                ylabel='Y (m)',
                title=f'{title_suffix}-Event {int(event_id[0])}',
                aspect='equal'
            )
            ax.xaxis.label.set_fontsize(12)
            ax.yaxis.label.set_fontsize(12)
            ax.title.set_fontsize(14)

            # 图例
            handles, labels = ax.get_legend_handles_labels()
            ax.legend(
                handles, labels, 
                loc='upper right',
                fontsize=6, 
                ncol=1, 
                columnspacing=0.8
            )
            
            plt.tight_layout()
            pdf.savefig(fig)
            plt.close()

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='BESIII Event visualization with custom color gradient')
    parser.add_argument('--predHits', required=True, help='input hits.csv')
    parser.add_argument('--output', default="display_custom_gradient.pdf", help='output PDF file path')
    parser.add_argument('--max_events', type=int, default=10, help='maximum number of events to display')
    parser.add_argument('--mode', default='single', choices=['single', 'dual'], help='visualization mode')
    args = parser.parse_args()

    visualize_tracks(args)
