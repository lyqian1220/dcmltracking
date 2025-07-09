import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import argparse
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Circle

def calculate_track_parameters(cond):
    """Calculate the center and radius of the track"""
    pt = np.sqrt(cond['p_momx']**2 + cond['p_momy']**2)
    r = pt * 333.564 / 100  # Convert to meters
    sign = 1 if cond['p_charge'] >= 0.5 else -1
    angle = np.arctan2(cond['p_momy'], cond['p_momx'])
    cx = cond['t_middle_x'] - r * np.cos(angle - sign * np.pi/2)
    cy = cond['t_middle_y'] - r * np.sin(angle - sign * np.pi/2)
    return pt, r, sign, cx, cy

def visualize_tracks(args):
    """Core visualization process"""
    df_hits = pd.read_csv(args.input1)
    df_mcPar = pd.read_csv(args.input2)
    mode = args.mode.lower()

    with PdfPages(args.output) as pdf:
        for event_num, (event_id, event_data) in enumerate(df_hits.groupby('t_event')):
            if event_num >= args.max_events:
                break

            fig, ax = plt.subplots(figsize=(10, 10))
            ax.add_patch(Circle((0,0), 0.81, fill=False, linestyle='-', alpha=0.5, color='black'))
            ax.add_patch(Circle((0,0), 0.06, fill=False, linestyle='-', alpha=0.5, color='black'))

            results_data = df_mcPar[df_mcPar['event'] == event_id].copy()
            results_data['t_pt'] = np.sqrt(results_data['initialFourMomentumx']**2 + results_data['initialFourMomentumy']**2)
            t_pt_value = results_data['t_pt'].iloc[0]
            t_pt_text = f"t_pt = {t_pt_value:.4f} GeV/c"
            cond_points = event_data[event_data['if_cond'] == 1]
            if not cond_points.empty:
                cond = cond_points.iloc[0]
                pt_value = np.sqrt(cond['p_momx']**2 + cond['p_momy']**2)
                p_pt_text = f"p_pt = {pt_value:.4f} GeV/c"


            else:
                p_pt_text = "p_pt = N/A"

            # Add text to the figure
            info_text = f"Event ID: {event_id}\n{p_pt_text}\n{t_pt_text}"
            ax.text(0.02, 0.98, info_text,
                   transform=ax.transAxes,
                   ha='left', va='top',
                   bbox=dict(facecolor='white', alpha=0.8),
                   fontsize=10)
            # ========== General processing ==========
            # Generate hit_index
            event_data['hit_index'] = event_data.groupby(['t_event', 't_middle_x', 't_middle_y']).ngroup()

            # Original track points
            original_tracks = {}
            if mode == 'dual':
                original_tracks[1] = event_data[event_data['t_trackIndex'] == 1]
                original_tracks[2] = event_data[event_data['t_trackIndex'] == 2]
                colors = {1: 'orange', 2: 'green'}
            else:
                original_tracks[1] = event_data[event_data['t_trackIndex'] == 1]
                colors = {1: 'orange'}

            for track_id, df_track in original_tracks.items():
                ax.scatter(df_track['t_middle_x'], df_track['t_middle_y'],
                          color=colors[track_id], marker='.', s=20,
                          label=f'Original Track {track_id}' if mode=='dual' else 'Original Track',
                          alpha=0.7)

            # ========== Mode-specific processing ==========
            if mode == 'dual':
                # Dual track mode specific processing
                merged = pd.merge(
                    event_data[event_data['recTrackId'] == 0],
                    event_data[event_data['recTrackId'] == 1],
                    on=['t_event', 'hit_index', 't_middle_x', 't_middle_y'],
                    suffixes=('_0', '_1'),
                    how='outer'
                ).fillna({'if_rec_0': 0, 'if_rec_1': 0, 't_trackIndex_0': -1, 't_trackIndex_1': -1})

                # Noise point processing
                noise_mask = (merged['t_trackIndex_0'] == 0) & (merged['t_trackIndex_1'] == 0)
                noise_points = merged[noise_mask]

                # Correct reconstruction processing
                for track_id in [1, 2]:
                    mask = (
                        ((merged[f't_trackIndex_0'] == track_id) & (merged[f'if_rec_0'] == 1)) |
                        ((merged[f't_trackIndex_1'] == track_id) & (merged[f'if_rec_1'] == 1))
                    )
                    correct_reco = merged[mask]
                    ax.scatter(correct_reco['t_middle_x'], correct_reco['t_middle_y'],
                              edgecolor=colors[track_id], facecolor='none', marker='o', s=25,
                              label=f'Correct Reco Track{track_id}')

            else:  # Single track mode
                # Noise point processing
                noise_points = event_data[event_data['t_trackIndex'] == 0]
                # Correct reconstruction processing
                correct_reco = event_data[
                    (event_data['t_trackIndex'] == 1) &
                    (event_data['if_rec'] == 1)
                ]
                ax.scatter(correct_reco['t_middle_x'], correct_reco['t_middle_y'],
                          edgecolor='orange', facecolor='none', marker='o', s=25,
                          label='Correct Reco')

            # ========== General elements ==========
            # Draw noise points
            ax.scatter(noise_points['t_middle_x'], noise_points['t_middle_y'],
                      color='gray', marker='o', s=20, label='Noise', alpha=0.6)

            # Condensate point processing
            cond_points = event_data[event_data['if_cond'] == 1]
            condensate_colors = ['blue', 'cyan'] if mode=='dual' else ['blue']

            for track_id, color in enumerate(condensate_colors):
                track_cond = cond_points[cond_points['recTrackId'] == track_id].head(1)
                if not track_cond.empty:
                    ax.scatter(track_cond['t_middle_x'], track_cond['t_middle_y'],
                              marker='*', color=color, s=150,
                              label=f'Condensate Track{track_id+1}' if mode=='dual' else 'Condensate',
                              zorder=5)

                    # Draw theoretical track
                    cond = track_cond.iloc[0]
                    pt, r, sign, cx, cy = calculate_track_parameters(cond)
                    edge_color = colors[cond['t_trackIndex']] if mode=='dual' else 'orange'

                    ax.add_patch(Circle(
                        (cx, cy), r, fill=False,
                        edgecolor=edge_color, linestyle='-',
                        linewidth=1.5, alpha=0.8, zorder=0
                    ))

            # Figure decoration
            title_suffix = "Dual Tracks" if mode=='dual' else "Single Track"
            ax.set(xlim=(-0.81,0.81), ylim=(-0.81,0.81),
                  xlabel='X (m)', ylabel='Y (m)',
                  title=f'Event {event_id} - {title_suffix}')

            handles, labels = ax.get_legend_handles_labels()
            ax.legend(handles, labels, loc='upper right',
                     fontsize=8, ncol=2, columnspacing=0.8)

            pdf.savefig(fig)
            plt.close()

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='BESIII Event visualization')
    parser.add_argument('--inputHit', required=True, help='input hits.csv')
    parser.add_argument('--inputTrack', required=True, help='input results.csv')
    parser.add_argument('--output', default="display.pdf", help='output PDF file path')
    parser.add_argument('--max_events', type=int, default=10, help='maximum number of events to display')
    parser.add_argument('--mode', default='single', choices=['single', 'dual'], help='visualization mode: single-single track, dual-dual tracks')
    args = parser.parse_args()

    visualize_tracks(args)

#==============================================Single Track Mode====================================================
#  python display_event.py --input evaluation_hits_1track.csv --output single.pdf --mode single --max_events 100
#===========================================================================================================

#==============================================Dual Track Mode====================================================
#  python display_event.py --input evaluation_hits_2track.csv --output dual.pdf --mode dual --max_events 100
#===========================================================================================================
