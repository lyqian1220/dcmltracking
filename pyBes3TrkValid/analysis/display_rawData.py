import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import argparse
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Circle

def visualize_raw_tracks(args):
    """Core visualization process for raw data only"""
    df_rawData = pd.read_csv(args.rawData, index_col=False)
    grouped_rawData = df_rawData.groupby(['run', 'event'])
    # print(df_rawData)
    
    mode = args.mode.lower()
    max_possible_events = len(grouped_rawData)
    if args.max_events > max_possible_events:
        print(f"Reached maximum event limit: {max_possible_events}. Stopping.")
        args.max_events = max_possible_events

    with PdfPages(args.output) as pdf:
        for event_num, ((run_id, event_id), raw_event_data) in enumerate(grouped_rawData):
            if event_num >= args.max_events:
                break
            print(f"Processing run: {run_id}, event: {event_id}")

            fig, ax = plt.subplots(figsize=(6, 6))
            ax.add_patch(Circle((0,0), 0.81, fill=False, linestyle='-', alpha=0.5, color='black'))
            ax.add_patch(Circle((0,0), 0.06, fill=False, linestyle='-', alpha=0.5, color='black'))

            t_pt_value = None
            if mode == 'single':
                # 单轨迹模式 - 只显示trackIndex为1的轨迹
                signal_rawData = raw_event_data[raw_event_data['trackIndex'] != 0]
                noise_rawData = raw_event_data[raw_event_data['trackIndex'] == 0]
                # print(signal_rawData['middleX'])
                if not signal_rawData.empty:
                    # print("Signal hits found.")
                    # 计算横动量
                    selected_signal = signal_rawData.sample(n=1).iloc[0]
                    t_pt_value = np.sqrt(selected_signal['initialMomX']**2 + selected_signal['initialMomY']** 2)
                    # print(f"truth_pt: {t_pt_value}")
                    # ax.scatter(raw_event_data['middleX']/100, raw_event_data['middleY']/100, 
                    #           color='gray', marker='.', s=30,
                    #           label='hits', alpha=0.7)
                    # 绘制原始轨迹点
                    ax.scatter(signal_rawData['middleX']/100, signal_rawData['middleY']/100, 
                              color='orange', marker='.', s=30,
                              label='signal', alpha=1)
                    ax.scatter(noise_rawData['middleX']/100, noise_rawData['middleY']/100, 
                              color='gray', marker='.', s=30,
                              label='noise', alpha=1)
            else:  # 双轨迹模式
                # 显示trackIndex为1和2的轨迹
                track_colors = {1: 'orange', 2: 'green'}
                for track_id in [1, 2]:
                    track_data = raw_event_data[raw_event_data['trackIndex'] == track_id]
                    if not track_data.empty:
                        # 绘制轨迹点
                        ax.scatter(track_data['middleX'], track_data['middleY'],  # 假设原始数据使用middleX和middleY列表示位置
                                  color=track_colors[track_id], marker='.', s=20,
                                  label=f'Raw Track {track_id}', alpha=0.7)
                        
                        # 计算并显示第一个轨迹点的横动量
                        if track_id == 1:  # 只计算第一个轨迹的横动量
                            selected_track = track_data.sample(n=1).iloc[0]
                            t_pt_value = np.sqrt(selected_track['initialMomX']**2 + selected_track['initialMomY']** 2)
                            # print(f"Track 1 truth_pt: {t_pt_value}")

            # 处理横动量文本显示
            # if t_pt_value is not None:
            #     t_pt_text = f"t_pt = {t_pt_value:.4f} GeV/c"
            # else:
            #     t_pt_text = "t_pt = N/A"

            # # 添加文本到图形
            # ax.text(0.02, 0.98, t_pt_text,
            #        transform=ax.transAxes,
            #        ha='left', va='top',
            #        bbox=dict(facecolor='white', alpha=0.8),
            #        fontsize=10)

            # 图形装饰
            title_suffix = "Dual Tracks" if mode=='dual' else "Single Track"
            ax.set(xlim=(-0.81,0.81), ylim=(-0.81,0.81),
                  xlabel='X (m)', ylabel='Y (m)',
                  title=f'Run {int(run_id)}, Event {int(event_id)} - {title_suffix} (Raw Data Only)')

            handles, labels = ax.get_legend_handles_labels()
            ax.legend(handles, labels, loc='upper right',
                     fontsize=14, ncol=2, columnspacing=0.8, handletextpad=0.1, )

            pdf.savefig(fig)
            plt.close()

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='BESIII Raw Data Visualization (Raw Data Only)')
    parser.add_argument('--rawData', required=True, help='input raw data.csv')
    parser.add_argument('--output', default="rawdata_display.pdf", help='output PDF file path')
    parser.add_argument('--max_events', type=int, default=10, help='maximum number of events to display')
    parser.add_argument('--mode', default='single', choices=['single', 'dual'], help='visualization mode: single-single track, dual-dual tracks')
    args = parser.parse_args()

    visualize_raw_tracks(args)

#==============================================Single Track Mode====================================================
#  python rawdata_visualization.py --rawData raw_data.csv --output raw_single.pdf --mode single --max_events 100
#===========================================================================================================

#==============================================Dual Track Mode====================================================
#  python rawdata_visualization.py --rawData raw_data.csv --output raw_dual.pdf --mode dual --max_events 100
#===========================================================================================================
    