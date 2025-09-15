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
    df_predHits = pd.read_csv(args.predHits)
    df_rawData = pd.read_csv(args.rawData, index_col=False)
    
    grouped_predHits = df_predHits.groupby(['t_run', 't_event'])
    grouped_rawData = df_rawData.groupby(['run', 'event'])
    
    mode = args.mode.lower()
    print(f"Visualization mode: {mode}")
    max_possible_events = len(grouped_predHits)
    
    if args.max_events > max_possible_events:
        print(f"Reached maximum event limit: {max_possible_events}. Stopping.")
        args.max_events = max_possible_events

    with PdfPages(args.output) as pdf:
        for event_num, ((t_run_id, t_event_id), p_event_data) in enumerate(grouped_predHits):
            if event_num >= args.max_events:
                break
            print(f"Processing t_run: {t_run_id}, t_event: {t_event_id}")

            fig, ax = plt.subplots(figsize=(5, 5), dpi=300)
            ax.add_patch(Circle((0,0), 0.81, fill=True, linestyle='-', alpha=0.6, facecolor='whitesmoke', edgecolor='gray'))
            ax.add_patch(Circle((0,0), 0.06, fill=False, linestyle='-', alpha=0.6, color='black'))
            
            # ===========truth pt============
            try:
                grouped_rawData_copy = grouped_rawData.get_group((t_run_id, t_event_id)).copy()
                print(f"Found corresponding raw data.")

                if mode == 'single':
                    signal_rawData = grouped_rawData_copy[grouped_rawData_copy['trackIndex'] == 1]
                    if not signal_rawData.empty:
                        selected_signal = signal_rawData.sample(n=1).iloc[0]
                        t_pt_value = np.sqrt(selected_signal['initialMomX']**2 + selected_signal['initialMomY']** 2)
            except KeyError:
                print(f"No raw data found.")

            if t_pt_value is not None:
                t_pt_text = f"$p_T^{{truth}} = {t_pt_value:.3f}$ GeV/$c$"
            else:
                t_pt_text = "$p_T^{truth} = None$"
            
            # ===========pred pt============
            cond_points = p_event_data[p_event_data['if_cond'] == 1]
            if not cond_points.empty:
                cond = cond_points.iloc[0]
                p_pt_value = np.sqrt(cond['p_momx']**2 + cond['p_momy']** 2)
                if p_pt_value is not None:
                    p_pt_text = f"$p_T^{{pred}} = {p_pt_value:.3f}$ GeV/$c$"
                else:
                    p_pt_text = "$p_T^{pred} = None$"

            # ===========info pt============
            info_text = f"{t_pt_text}\n{p_pt_text}"
            # ax.text(
            #     0.02, 0.02, info_text, transform=ax.transAxes,
            #     ha='left', va='bottom',
            #     bbox=dict(
            #         facecolor='white',
            #         alpha=0.5,
            #         edgecolor='lightgray', 
            #         linewidth=1
            #     ),
            #     fontsize=10
            # )


            p_event_data['hit_index'] = p_event_data.groupby(['t_run', 't_event', 't_middle_x', 't_middle_y']).ngroup()

            # ========simulation signal hit drawing============
            original_tracks = {}
            # color = (110/255, 59/255, 131/255) #purple
            color = (225/255, 128/255, 96/255) # blue green
            if mode == 'dual':
                original_tracks[1] = p_event_data[p_event_data['t_trackIndex'] == 1]
                original_tracks[2] = p_event_data[p_event_data['t_trackIndex'] == 2]
                colors = {1: color, 2: 'green'}
            else:
                original_tracks[1] = p_event_data[p_event_data['t_trackIndex'] == 1]
                colors = {1: color}

            for track_id, df_track in original_tracks.items():
                ax.scatter(df_track['t_middle_x'], df_track['t_middle_y'],
                          color=colors[track_id], marker='o', s=5,
                          label=f'Signal {track_id}' if mode=='dual' else 'Signal',
                          alpha=1, zorder=2)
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
                # correct reced signal
                correct_reco = p_event_data[
                    (p_event_data['t_trackIndex'] == 1) &
                    (p_event_data['if_rec'] == 1)
                ]
                # correct_reco = p_event_data[p_event_data['if_rec'] == 1]
                wrong_reco = p_event_data[
                    (p_event_data['t_trackIndex'] == 0) &
                    (p_event_data['if_rec'] == 1)
                ]
                color=(220/255, 151/255, 32/255)
                ax.scatter(correct_reco['t_middle_x'], correct_reco['t_middle_y'],
                          edgecolor=(225/255, 128/255, 96/255), facecolor='none', marker='o', s=25,
                          label='Correct Reconstruction', zorder=3)
                ax.scatter(wrong_reco['t_middle_x'], wrong_reco['t_middle_y'],
                          edgecolor='crimson', facecolor='none', marker='o', s=25,
                          label='Wrong Reconstruction', zorder=3)

            if not noise_points.empty:
                ax.scatter(noise_points['t_middle_x'], noise_points['t_middle_y'],
                          color='gray', marker='o', s=5, label='Noise', alpha=1)

            cond_points = p_event_data[p_event_data['if_cond'] == 1]
            # blue = (255/255, 132/255, 124/255)
            green = (91/255, 142/255, 125/255)
            purple = (0/255, 157/255, 115/255)
            condensate_colors = [purple, green] if mode=='dual' else [purple]

            for track_id, color in enumerate(condensate_colors):
                track_cond = cond_points[cond_points['recTrackId'] == track_id].head(1)
                if not track_cond.empty:
                    ax.scatter(
                            track_cond['t_middle_x'], track_cond['t_middle_y'],
                            marker='*',  # 三角形
                            facecolor=(45/255, 64/255, 105/255),  # 填充色
                            edgecolor='none',  # 边框颜色与原颜色一致
                            linewidth=0.5,  # 边框加粗（默认1，3足够醒目）
                            s=80,
                            label=f'Condensate Track{track_id+1}' if mode=='dual' else 'Condensation Point',
                            zorder=10,
                            alpha=0.9
                        )

                    cond = track_cond.iloc[0]
                    pt, r, sign, cx, cy = calculate_track_parameters(cond)

                    # ax.add_patch(Circle(
                    #     (cx, cy), r, fill=False,
                    #     edgecolor=(45/255, 64/255, 105/255), linestyle='-',
                    #     linewidth=1, alpha=1, zorder=9
                    # ))
                    # ax.plot(
                    #     [], [],  # 空数据，线不显示在图上
                    #     linestyle='-',
                    #     linewidth=0.8,
                    #     color='black',
                    #     label="track"  # 绑定图例名称，这行的图例就是线段样式
                    # )

            # 图形装饰
            # title_suffix = "Dual Tracks" if mode=='dual' else "Single Track"
            ax.set(xlim=(-0.9,0.9), ylim=(-0.9,0.9),
                  xlabel='X (m)', ylabel='Y (m)',
                  )
                  

            ax.axis('off')

            handles, labels = ax.get_legend_handles_labels()
            # ax.legend(handles, labels, loc='upper right',
            #          fontsize=6, ncol=1, columnspacing=0.8)
            try:
                noise_index = labels.index('Noise')
                # 创建新的标签和句柄列表，将noise移到第二位
                new_labels = []
                new_handles = []
                
                # 添加第一个元素（保留原第一个图例）
                if len(labels) > 0:
                    new_labels.append(labels[0])
                    new_handles.append(handles[0])
                
                # 添加noise作为第二个元素
                new_labels.append(labels[noise_index])
                new_handles.append(handles[noise_index])
                
                # 添加剩余元素（排除已添加的第一个和noise）
                for i in range(len(labels)):
                    if i != 0 and i != noise_index:
                        new_labels.append(labels[i])
                        new_handles.append(handles[i])
                
                # 使用新的顺序设置图例
                ax.legend(new_handles, new_labels, loc='upper right',
                        fontsize=8, ncol=1,  # 保持纵向排列
                        labelspacing=0.6)
            except ValueError:
                # 如果没有找到'Noise'标签，使用默认顺序
                ax.legend(handles, labels, loc='upper right',
                        fontsize=10, ncol=1,
                        labelspacing=0.8)
            plt.tight_layout()
            pdf.savefig(fig)
            plt.close()

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='BESIII Event visualization')
    parser.add_argument('--predHits', required=True, help='input hits.csv')
    parser.add_argument('--rawData', required=True, help='input data.csv')
    parser.add_argument('--output', default="display.pdf", help='output PDF file path')
    parser.add_argument('--max_events', type=int, default=10, help='maximum number of events to display')
    parser.add_argument('--mode', default='single', choices=['single', 'dual'], help='visualization mode: single-single track, dual-dual tracks')
    args = parser.parse_args()

    visualize_tracks(args)

#==============================================Single Track Mode====================================================
#  python display_event.py --predHits evaluation_hits_1track.csv --rawData raw_data.csv --output single.pdf --mode single --max_events 100
#===========================================================================================================

#==============================================Dual Track Mode====================================================
#  python display_event.py --predHits evaluation_hits_2track.csv --rawData raw_data.csv --output dual.pdf --mode dual --max_events 100
#===========================================================================================================
# python display.py --predHits /afs/ihep.ac.cn/users/l/lyqian1220/hpcfs/besgnn_results/results_pipi/ACAT1/p211_new_hits_5H_0p5_0p25.csv --rawData /afs/ihep.ac.cn/users/l/lyqian1220/publicfs/ACAT/pipi/test_1w/csv/p211_new/single_pi+_1_0.csv --max_events 100 --output new_pi+_RL.pdf