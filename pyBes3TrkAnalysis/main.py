
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
import os
import matplotlib.pyplot as plt

from performance import track
from performance import hit
from performance import config
from performance import data_loader
from performance import initializer
from performance import resolution

def generate_plots(
    file_trad,
    file_ml,
    file_trad_MDC,
    file_ml_MDC,
    cache_path,
    output_pdf,
    param_names=["dr"]
):
    data = data_loader.load_all_data(
        file_trad=file_trad,
        file_ml=file_ml,
        cache_path=cache_path,
    )

    track_types_1 = ["Mdc", "Kal"]
    track_types_2 = ["Mdc"]
    hit_data_types = {
        "eff_pt", "eff_cos", "eff_phi", "purity_pt", "purity_cos", "purity_phi"
    }
    param_names = {"dr", "phi0", "kappa", "dz", "tanl", "px", "py", "pz", "pT", "p"}
    track_type_map = {
        "Good": (False, data["good_track_dict"]["status"]["trad"], data["good_track_dict"]["status"]["ml"], (0.8, 1.02)),
        "Charge": (True, data["good_track_dict"]["status"]["trad"], data["good_track_dict"]["status"]["ml"], (0.8, 1.02)),
        "Fake": (False, data["fake_track_dict"]["status"]["trad"], data["fake_track_dict"]["status"]["ml"], (-0.1, 0.1)),
        "Clone": (False, data["clone_track_dict"]["trad"], data["clone_track_dict"]["ml"], (-0.1, 0.1))
    }

    with PdfPages(output_pdf) as pdf:
        #plot resolution
        for param_name in param_names:
            for track_type in track_types_1:
                fig = resolution.plot(
                    mc_dict=data["mc_dict"],
                    evt_trad=data["evt"]["trad"], evt_ml=data["evt"]["ml"],
                    good_track_dict_trad=data["good_track_dict"]["status"]["trad"],
                    good_track_dict_ml=data["good_track_dict"]["status"]["ml"],
                    track_type=track_type, param_name=param_name,
                    is_rk=True, cache_path=cache_path
                )
                pdf.savefig(fig)
                plt.close(fig)
            
            for track_type in track_types_2:
                fig = resolution.plot(
                    mc_dict=data["mc_dict"],
                    evt_trad=file_trad_MDC, evt_ml=file_ml_MDC,
                    good_track_dict_trad=data["good_track_dict"]["nostatus"]["trad"],
                    good_track_dict_ml=data["good_track_dict"]["nostatus"]["ml"],
                    track_type=track_type, param_name=param_name,
                    is_rk=False, cache_path=cache_path)
                pdf.savefig(fig)
                plt.close(fig)
        
        # plot track efficiency
        for x_type, x_params in config.xvar_configs.items():
            for track_type in track_type_map.keys():
                is_charge, track_dict_trad, track_dict_ml, ylim = track_type_map[track_type]
                fig = track.plot_efficiency(
                    mc_dict=data["mc_dict"],
                    track_type=track_type,
                    is_charge=is_charge,
                    evt_trad=data["evt"]["trad"],
                    evt_ml=data["evt"]["ml"],
                    track_dict_trad=track_dict_trad,
                    track_dict_ml=track_dict_ml,
                    track_mdc_dict_trad=data["track_mdc_info_dict"]["trad"],
                    track_mdc_dict_ml=data["track_mdc_info_dict"]["ml"],
                    track_kal_dict_trad=data["track_kal_info_dict"]["trad"],
                    track_kal_dict_ml=data["track_kal_info_dict"]["ml"],
                    x_type=x_type,
                    xbins=x_params["bins"],
                    xlabel=x_params["xlabel"],
                    ylim=ylim,
                    cache_path=cache_path
                )
                pdf.savefig(fig)
                plt.close(fig)
        
            
        #plot hit efficiency and purity violin plots
        for data_type in hit_data_types:
            data_config = config.hit_violin_config(data_type)
            fig = hit.plot_violin(
                data=data["hit_violin_data"][data_type],
                bins=data_config["bins"],
                xlabel=data_config["xlabel"],
                ylabel=data_config["ylabel"],
                ylim=data_config["ylim"],
                yticks=data_config["yticks"],
            )
            pdf.savefig(fig)
            plt.close(fig)
    
    print(f"All the plots have been saved to: {output_pdf}")


if __name__ == "__main__":
    file_trad = "/sharefs/bes/lyqian1220/fit/results_check_kal/single_11_trad_2k.rec"
    file_ml = "/sharefs/bes/lyqian1220/fit/results_check_kal/single_11_ml_2k.rec"
    file_trad_MDC = "/sharefs/bes/lyqian1220/fit/results_check_kal/single_11_trad_MDC_2k.rec"
    file_ml_MDC = "/sharefs/bes/lyqian1220/fit/results_check_kal/single_11_ml_MDC_2k.rec"
    cache_path = "./cache/track_2k_4"
    output_pdf = "track_efficiency_pdf/test_2k_4.pdf"

    
    generate_plots(
        file_trad=file_trad,
        file_ml=file_ml,
        file_trad_MDC=file_trad_MDC,
        file_ml_MDC=file_ml_MDC,
        cache_path=cache_path,
        output_pdf=output_pdf
    )
