from matplotlib.backends.backend_pdf import PdfPages
import matplotlib.pyplot as plt
import numpy as np
import os
import sys

current_dir = os.path.dirname(os.path.abspath(__file__))
root_dir = os.path.abspath(os.path.join(current_dir, ".."))
sys.path.append(root_dir)

from src.performance import (
    track, hit, config, data_loader, resolution, parser
)
from src.performance.analysis import plot_eff_purity_distributions

def generate_plots(
    data_type,
    min_hits,
    particle_id,
    file_trad,
    file_ml,
    file_trad_MDC,
    file_ml_MDC,
    cache_root,
    output_pdf,
):  

    pdf_basename = os.path.splitext(os.path.basename(output_pdf))[0]
    cache_path = os.path.join(cache_root, pdf_basename)

    os.makedirs(cache_path, exist_ok=True)
    print(f"Cache directory created successfully: {cache_path}")

    output_dir = os.path.dirname(output_pdf)
    os.makedirs(output_dir, exist_ok=True)
    print(f"PDF output directory created successfully: {output_dir}")

    data_MDC = data_loader.load_all_data(
        file_trad_MDC,
        file_ml_MDC,
        min_hits,
        particle_id,
        isMDC=True,
        cache_path=cache_path,
    )

    data = data_loader.load_all_data(
        file_trad,
        file_ml,
        min_hits,
        particle_id,
        isMDC=False,
        cache_path=cache_path,
    )

    track_types_1 = ["Mdc", "Kal"]
    track_types_2 = ["Mdc"]
    hit_data_types = {
        "eff_pt", "eff_cos", "eff_phi", "purity_pt", "purity_cos", "purity_phi"
    }
    param_names = {"dr", "phi0", "kappa", "dz", "tanl", "px", "py", "pz", "pT", "p"}
    track_type_map = {
        "Good": (False, data["good_track_dict"]["trad"], data["good_track_dict"]["ml"], (0.96, 1.02)),
        "Charge": (True, data["good_track_dict"]["trad"], data["good_track_dict"]["ml"], (0.96, 1.02)),
        "Fake": (False, data["fake_track_dict"]["trad"], data["fake_track_dict"]["ml"], (-0.2, 0.2)),
        "Clone": (False, data["clone_track_dict"]["trad"], data["clone_track_dict"]["ml"], (-0.1, 0.1))
    }

    with PdfPages(output_pdf) as pdf:
        print("Process0: hit purity plot analysis...")
        fig = plot_eff_purity_distributions(data["all_matched_dict"]["trad"])
        pdf.savefig(fig)
        plt.close(fig)

        fig = plot_eff_purity_distributions(data["all_matched_dict"]["ml"])
        pdf.savefig(fig)
        plt.close(fig)
        


        print("Process1: Starting resolution plot generation (MDC and Kal tracks)...")
        total_plots = len(param_names) * (len(track_types_1) + len(track_types_2))
        current_plot = 1  # Track current progress

        # --------------------------
        # 1. Resolution plots
        # --------------------------
        for param_idx, param_name in enumerate(param_names, 1):
            print(f"\n----- Processing parameter {param_idx}/{len(param_names)}: {param_name} -----")

            # First track type group (is_rk=True, non-MDC data)
            print(f"  Processing track type group 1 (is_rk=True)...")
            for track_type in track_types_1:
                print(f"    Plot {current_plot}/{total_plots}: Parameter={param_name}, Track type={track_type}, Data type=Standard")
                fig = resolution.plot(
                    common_mc_info_dict=data["mc_info_dict"]["common"],
                    track_dict_trad=data["track_info_dict"][track_type]["trad"],
                    track_dict_ml=data["track_info_dict"][track_type]["ml"],
                    good_track_dict_trad=data["good_track_dict"]["trad"],
                    good_track_dict_ml=data["good_track_dict"]["ml"],
                    track_type=track_type, param_name=param_name,
                    is_rk=True, cache_path=cache_path
                )
                pdf.savefig(fig)
                plt.close(fig)
                print(f"    Completed plot {current_plot}/{total_plots}: Saved to PDF")
                current_plot += 1
            
            # Second track type group (is_rk=False, MDC data)
            print(f"  Processing track type group 2 (is_rk=False, MDC data)...")
            for track_type in track_types_2:
                print(f"    Plot {current_plot}/{total_plots}: Parameter={param_name}, Track type={track_type}, Data type=MDC")
                fig = resolution.plot(
                    common_mc_info_dict=data["mc_info_dict"]["common"],
                    track_dict_trad=data_MDC["track_info_dict"][track_type]["trad"],
                    track_dict_ml=data_MDC["track_info_dict"][track_type]["ml"],
                    good_track_dict_trad=data_MDC["good_track_dict"]["trad"],
                    good_track_dict_ml=data_MDC["good_track_dict"]["ml"],
                    track_type=track_type, param_name=param_name,
                    is_rk=False, cache_path=cache_path)
                pdf.savefig(fig)
                plt.close(fig)
                print(f"    Completed plot {current_plot}/{total_plots}: Saved to PDF")
                current_plot += 1
        
        # --------------------------
        # 2. Track efficiency plots
        # --------------------------
        print("\nProcess2: Starting track efficiency plot generation...")
        # Calculate total efficiency plots for progress tracking
        total_efficiency_plots = len(config.xvar_configs) * len(track_type_map)
        current_eff_plot = 1
        for x_idx, (x_type, x_params) in enumerate(config.xvar_configs.items(), 1):
            print(f"\n  Processing x-variable group {x_idx}/{len(config.xvar_configs)}: {x_type}")
            for track_idx, track_type in enumerate(track_type_map.keys(), 1):
                print(f"    Plot {current_eff_plot}/{total_efficiency_plots}: x-type={x_type}, Track type={track_type}")

                is_charge, track_dict_trad, track_dict_ml, ylim = track_type_map[track_type]

                fig = track.plot_efficiency(
                    common_mc_info_dict=data["mc_info_dict"]["common"],
                    data_type=data_type,
                    track_type=track_type,
                    is_charge=is_charge,
                    track_dict_trad=track_dict_trad,
                    track_dict_ml=track_dict_ml,
                    track_mdc_dict_trad=data["track_info_dict"]["Mdc"]["trad"],
                    track_mdc_dict_ml=data["track_info_dict"]["Mdc"]["ml"],
                    track_kal_dict_trad=data["track_info_dict"]["Kal"]["trad"],
                    track_kal_dict_ml=data["track_info_dict"]["Kal"]["ml"],
                    x_type=x_type,
                    xbins=x_params["bins"],
                    xlabel=x_params["xlabel"],
                    ylim=ylim,
                    cache_path=cache_path
                )
                pdf.savefig(fig)
                plt.close(fig)
                print(f"    Completed efficiency plot {current_eff_plot}/{total_efficiency_plots}: Saved to PDF")
                current_eff_plot += 1
        
            
        # --------------------------
        # 3. Hit efficiency & purity violin plots
        # --------------------------
        print("\nProcess3: Starting hit efficiency and purity violin plots...")
        total_violin_plots = len(hit_data_types)
        current_violin_plot = 1
        for y_type in hit_data_types:
            print(f"  Plot {current_violin_plot}/{total_violin_plots}: Yaxis type={y_type}")

            data_config = config.hit_violin_config(y_type)

            fig = hit.plot_violin(
                data=data["hit_violin_data"][y_type],
                bins=data_config["bins"],
                xlabel=data_config["xlabel"],
                ylabel=data_config["ylabel"],
                ylim=data_config["ylim"],
                yticks=data_config["yticks"],
                data_type=data_type,
            )
            pdf.savefig(fig)
            plt.close(fig)
            print(f"  Completed violin plot {current_violin_plot}/{total_violin_plots}: Saved to PDF")
            current_violin_plot += 1

    # Final completion message
    # print(f"\n===== All plots generated successfully! Total plots saved: {total_plots + total_efficiency_plots + total_violin_plots} =====")
    # print(f"All results saved to PDF: {output_pdf}")


if __name__ == "__main__":
    import time
    start_time = time.time()
    ap = parser.get_parser()
    args = ap.parse_args()

    file_trad = f"{args.root_dir}/{args.file_trad}"
    file_ml = f"{args.root_dir}/{args.file_ml}"
    file_trad_MDC = f"{args.root_dir}/{args.file_trad_mdc}"
    file_ml_MDC = f"{args.root_dir}/{args.file_ml_mdc}"
    
    # Generate data_type using the three parameters
    data_type = config.get_data_type(
        data_type=args.data_type,
        particle_type=args.particle_type,
        charge=args.particle_q
    )
    
    # Generate plots
    generate_plots(
        data_type=data_type, # used for plots labels
        min_hits=args.min_hits,
        particle_id=args.particle_id, # used for get_mc_dict
        file_trad=file_trad,
        file_ml=file_ml,
        file_trad_MDC=file_trad_MDC,
        file_ml_MDC=file_ml_MDC,
        cache_root=args.cache_root,
        output_pdf=args.output_pdf
    )
    
    end_time = time.time()
    elapsed_time = end_time - start_time
    print(f"Total execution time: {elapsed_time:.2f} seconds")