import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import argparse
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Circle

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
    """Core visualization process"""
    df_predHits = pd.read_csv(args.predHits, index_col=False)
    grouped_predHits = df_predHits.groupby(['event'])
    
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
            ax.add_patch(Circle((0,0), 0.81, fill=False, linestyle='none', alpha=0.5,))
            # ax.add_patch(Circle((0,0), 0.06, fill=False, linestyle='-', alpha=0.5, color='black'))

            # ========simulation signal hit drawing============
            original_tracks = {}
            # color = (110/255, 59/255, 131/255) #purple
            color_2 = (45/255, 64/255, 105/255)
            color_1 = (225/255, 128/255, 96/255)
            if mode == 'dual':
                original_tracks[1] = p_event_data[p_event_data['t_trackIndex'] == 1]
                original_tracks[2] = p_event_data[p_event_data['t_trackIndex'] == 2]
                colors = {1: color_1, 2: color_2}
            else:
                original_tracks[1] = p_event_data[p_event_data['t_lr_ambig'] == -1] #left
                original_tracks[2] = p_event_data[p_event_data['t_lr_ambig'] == 1] #right
                colors = {1: color_1, 2: color_2}

            for track_id, df_track in original_tracks.items():
                if track_id == 1:
                    label = 'Truth Ambiguity(Left)'
                elif track_id == 2:
                    label = 'Truth Ambiguity(Right)'
                ax.scatter(df_track['t_middle_x'], df_track['t_middle_y'],
                          color=colors[track_id], marker='o', s=5,
                          label=label,
                          alpha=1, zorder=1)
                        
            # ========end============
            
            # ========simulation noise hit drawing============
            if mode == 'dual':
                merged = pd.merge(
                    p_event_data[p_event_data['recTrackId'] == 0],
                    p_event_data[p_event_data['recTrackId'] == 1],
                    on=['t_run', 't_event', 'hit_index', 't_middle_x', 't_middle_y'],
                    suffixes=('_0', '_1'),
                    how='outer'
                ).fillna({'if_rec_0': 0, 'if_rec_1': 0, 't_trackIndex_0': -1, 't_trackIndex_1': -1})
                noise_mask = (merged['t_trackIndex_0'] == 0) & (merged['t_trackIndex_1'] == 0)
                noise_points = merged[noise_mask]

                for track_id in [1, 2]:
                    mask = (
                        ((merged[f't_trackIndex_0'] == track_id) & (merged[f'if_rec_0'] == 1)) |
                        ((merged[f't_trackIndex_1'] == track_id) & (merged[f'if_rec_1'] == 1))
                    )
                    correct_reco = merged[mask]
                    ax.scatter(correct_reco['t_middle_x'], correct_reco['t_middle_y'],
                              edgecolor=colors[track_id], facecolor='none', marker='o', s=25,
                              label=f'Matched Track{track_id}')

            else:
                noise_points = p_event_data[p_event_data['t_trackIndex'] == 0]
                p_lr_ambig_converted = np.where(p_event_data['p_lr_ambig'] > 0.5, 1, -1)
                base_cond = (p_event_data['t_trackIndex'] == 1) & (p_event_data['if_rec'] == 1)
                correct_cond_r = ((p_lr_ambig_converted == 1) & (p_event_data['t_lr_ambig'] == 1))  
                correct_cond_l = ((p_lr_ambig_converted == -1) & (p_event_data['t_lr_ambig'] == -1)) 
                wrong_cond = (
                    ((p_lr_ambig_converted == -1) & (p_event_data['t_lr_ambig'] == 1)) |  # 右错分为左
                    ((p_lr_ambig_converted == 1) & (p_event_data['t_lr_ambig'] == -1))    # 左错分为右
                )
                wrong_reco = p_event_data[base_cond & wrong_cond]
                correct_r = p_event_data[base_cond & correct_cond_r]
                correct_l = p_event_data[base_cond & correct_cond_l]

                
                color_correct_r = (45/255, 64/255, 105/255)
                color_correct_l = (225/255, 128/255, 96/255) #orange
                ax.scatter(
                    correct_l['t_middle_x'], correct_l['t_middle_y'],
                    edgecolor=color_correct_l, facecolor='none', marker='o', s=24,
                    label='Correct Ambiguity(Left)', zorder=5
                )
                ax.scatter(
                    correct_r['t_middle_x'], correct_r['t_middle_y'],
                    edgecolor=color_correct_r, facecolor='none', marker='o', s=24,
                    label='Correct Ambiguity(Right)', zorder=5
                )
                
                color_wrong = (220/255, 20/255, 60/255) # crimson red
                ax.scatter(
                    wrong_reco['t_middle_x'], wrong_reco['t_middle_y'],
                    edgecolor=color_wrong, facecolor='none', marker='^', s=24,
                    label='Wrong Prediction', zorder=6
                )

            if not noise_points.empty:
                ax.scatter(noise_points['t_middle_x'], noise_points['t_middle_y'],
                          color='gray', marker='o', s=5, label='Noise', alpha=1, zorder=0)

            
            title_suffix = "Left/Right Ambiguity"
            ax.set(xlim=(-0.81,0.81), ylim=(-0.81,0.81),
                  xlabel='X (m)', ylabel='Y (m)',
                  title=f'{title_suffix}-Event {int(event_id[0])}')

            handles, labels = ax.get_legend_handles_labels()
            ax.legend(handles, labels, loc='upper right',
                     fontsize=6, ncol=1, columnspacing=0.8)
            # try:
            #     noise_index = labels.index('Noise')
            #     # 创建新的标签和句柄列表，将Noise移到第三位
            #     new_labels = []
            #     new_handles = []
                
            #     # 1. 先添加原前两个图例（保证前两位顺序不变）
            #     # 注意：需判断 labels 长度是否≥2，避免索引越界
            #     if len(labels) >= 1:
            #         new_labels.append(labels[0])
            #         new_handles.append(handles[0])
            #     if len(labels) >= 2:
            #         new_labels.append(labels[1])
            #         new_handles.append(handles[1])
                
            #     # 2. 添加Noise作为第三个元素
            #     new_labels.append(labels[noise_index])
            #     new_handles.append(handles[noise_index])
                
            #     # 3. 添加剩余元素（排除已添加的前两位和Noise）
            #     for i in range(len(labels)):
            #         # 跳过已加入的前两个索引和Noise的索引
            #         if i not in [0, 1, noise_index]:
            #             new_labels.append(labels[i])
            #             new_handles.append(handles[i])
                
            #     # 使用新顺序设置图例
            #     ax.legend(new_handles, new_labels, loc='upper right',
            #             fontsize=6, ncol=1,  # 保持纵向排列
            #             labelspacing=0.6)
            # except ValueError:
            #     # 未找到'Noise'标签时，使用默认顺序
            #     ax.legend(handles, labels, loc='upper right',
            #             fontsize=6, ncol=1,
            #             labelspacing=0.8)

            pdf.savefig(fig)
            plt.close()

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='BESIII Event visualization')
    parser.add_argument('--predHits', required=True, help='input hits.csv')
    parser.add_argument('--output', default="display.pdf", help='output PDF file path')
    parser.add_argument('--max_events', type=int, default=10, help='maximum number of events to display')
    parser.add_argument('--mode', default='single', choices=['single', 'dual'], help='visualization mode: single-single track, dual-dual tracks')
    args = parser.parse_args()

    visualize_tracks(args)
    # analysis_ambig(args)
    # analysis_ambig_norBypeak(args)


