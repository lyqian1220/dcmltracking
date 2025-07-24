import numpy as np
from performance import data_loader



xvar_configs = {
    "pT": {
        "bins": np.linspace(0.15, 1.5, 11),
        "xlabel": "pT (GeV/c)",
    },
    "cos": {
        "bins": np.linspace(-0.93, 0.93, 11),
        "xlabel": "cosθ",
    },
    "phi": {
        "bins": np.linspace(-np.pi, np.pi, 13),
        "xlabel": "φ (rad)",
    }
}

def resolution_config(param_name):
    """Return configuration for histogram bins based on param_name."""
    # 所有参数的配置，不再区分Mdc和Kal
    configs = {
        "dr": {
            "range_min": -1.0, 
            "range_max": 1.0, 
            "num_bins": 100,
            "diff_range_min": -0.1, 
            "diff_range_max": 0.1, 
            "diff_num_bins": 100,
            "xlabel": "dr [cm]"
        },
        "phi0": {
            "range_min": -1.0, 
            "range_max": 7.0, 
            "num_bins": 100,
            "diff_range_min": -0.015, 
            "diff_range_max": 0.015, 
            "diff_num_bins": 100,
            "xlabel": "phi0 [rad]"
        },
        "kappa": {
            "range_min": -15.0, 
            "range_max": 5.0, 
            "num_bins": 100,
            "diff_range_min": -0.1, 
            "diff_range_max": 0.1, 
            "diff_num_bins": 100,
            "xlabel": "kappa [GeV⁻¹]"
        },
        "dz": {
            "range_min": -4.0, 
            "range_max": 4.0, 
            "num_bins": 100,
            "diff_range_min": -1.0, 
            "diff_range_max": 1.0, 
            "diff_num_bins": 100,
            "xlabel": "dz [cm]"
        },
        "tanl": {
            "range_min": -4.0, 
            "range_max": 4.0, 
            "num_bins": 100,
            "diff_range_min": -0.04, 
            "diff_range_max": 0.04, 
            "diff_num_bins": 100,
            "xlabel": "tanl"
        },
        "px": {
            "range_min": -2.0, 
            "range_max": 2.0, 
            "num_bins": 100,
            "diff_range_min": -0.02, 
            "diff_range_max": 0.02, 
            "diff_num_bins": 100,
            "xlabel": "px [GeV/c]"
        },
        "py": {
            "range_min": -2.0, 
            "range_max": 2.0, 
            "num_bins": 100,
            "diff_range_min": -0.03, 
            "diff_range_max": 0.03, 
            "diff_num_bins": 100,
            "xlabel": "py [GeV/c]"
        },
        "pz": {
            "range_min": -3.0, 
            "range_max": 3.0, 
            "num_bins": 100,
            "diff_range_min": -0.03, 
            "diff_range_max": 0.03, 
            "diff_num_bins": 100,
            "xlabel": "pz [GeV/c]"
        },
        "pT": {
            "range_min": 0.0, 
            "range_max": 2.0, 
            "num_bins": 100,
            "diff_range_min": -0.05, 
            "diff_range_max": 0.05, 
            "diff_num_bins": 100,
            "xlabel": "pT [GeV/c]"
        },
        "p": {
            "range_min": 0.0, 
            "range_max": 5.0, 
            "num_bins": 100,
            "diff_range_min": -0.05, 
            "diff_range_max": 0.05, 
            "diff_num_bins": 100,
            "xlabel": "p [GeV/c]"
        }
    }

    # 默认配置
    default_config = {
        "range_min": -1.0, 
        "range_max": 1.0, 
        "num_bins": 100,
        "diff_range_min": -0.1, 
        "diff_range_max": 0.1, 
        "diff_num_bins": 100,
        "xlabel": ""
    }

    # 直接返回对应参数的配置，找不到则返回默认配置
    return configs.get(param_name, default_config)

def resolution_config_MDC(param_name):
    configs = {
        "dr": {
            "range_min": -1.0, 
            "range_max": 1.0, 
            "num_bins": 100,
            "diff_range_min": -0.1, 
            "diff_range_max": 0.1, 
            "diff_num_bins": 100,
            "xlabel": "dr [cm]"
        },
        "phi0": {
            "range_min": -1.0, 
            "range_max": 7.0, 
            "num_bins": 100,
            "diff_range_min": -0.015, 
            "diff_range_max": 0.015, 
            "diff_num_bins": 100,
            "xlabel": "phi0 [rad]"
        },
        "kappa": {
            "range_min": -15.0, 
            "range_max": 5.0, 
            "num_bins": 100,
            "diff_range_min": -0.1, 
            "diff_range_max": 0.1, 
            "diff_num_bins": 100,
            "xlabel": "kappa [GeV⁻¹]"
        },
        "dz": {
            "range_min": -4.0, 
            "range_max": 4.0, 
            "num_bins": 100,
            "diff_range_min": -1.0, 
            "diff_range_max": 1.0, 
            "diff_num_bins": 100,
            "xlabel": "dz [cm]"
        },
        "tanl": {
            "range_min": -4.0, 
            "range_max": 4.0, 
            "num_bins": 100,
            "diff_range_min": -0.04, 
            "diff_range_max": 0.04, 
            "diff_num_bins": 100,
            "xlabel": "tanl"
        },
        "px": {
            "range_min": -2.0, 
            "range_max": 2.0, 
            "num_bins": 100,
            "diff_range_min": -0.02, 
            "diff_range_max": 0.02, 
            "diff_num_bins": 100,
            "xlabel": "px [GeV/c]"
        },
        "py": {
            "range_min": -2.0, 
            "range_max": 2.0, 
            "num_bins": 100,
            "diff_range_min": -0.03, 
            "diff_range_max": 0.03, 
            "diff_num_bins": 100,
            "xlabel": "py [GeV/c]"
        },
        "pz": {
            "range_min": -3.0, 
            "range_max": 3.0, 
            "num_bins": 100,
            "diff_range_min": -0.03, 
            "diff_range_max": 0.03, 
            "diff_num_bins": 100,
            "xlabel": "pz [GeV/c]"
        },
        "pT": {
            "range_min": 0.0, 
            "range_max": 2.0, 
            "num_bins": 100,
            "diff_range_min": -0.05, 
            "diff_range_max": 0.05, 
            "diff_num_bins": 100,
            "xlabel": "pT [GeV/c]"
        },
        "p": {
            "range_min": 0.0, 
            "range_max": 5.0, 
            "num_bins": 100,
            "diff_range_min": -0.05, 
            "diff_range_max": 0.05, 
            "diff_num_bins": 100,
            "xlabel": "p [GeV/c]"
        }
    }

    # 默认配置
    default_config = {
        "range_min": -1.0, 
        "range_max": 1.0, 
        "num_bins": 100,
        "diff_range_min": -0.1, 
        "diff_range_max": 0.1, 
        "diff_num_bins": 100,
        "xlabel": ""
    }

    # 直接返回对应参数的配置，找不到则返回默认配置
    return configs.get(param_name, default_config)

def hit_violin_config(data_type):
    
    ylim = (0.5, 1.1)
    yticks = np.arange(0.5, 1.1, 0.1)
    pt_bins = np.array([0.15, 0.35, 0.55, 0.75, 0.95, 1.15, 1.35, 1.55])
    cos_bins = np.array([-1, -0.8, -0.6, -0.4, -0.2, 0.0, 0.2, 0.4, 0.6, 0.8, 1])
    phi_bins = np.linspace(-np.pi, np.pi, 11)
    
    configs = {
        "eff_pt": {
            "bins": pt_bins,  # 假设pt_bins已在外部定义
            "xlabel": "pT (GeV)",
            "ylabel": "Hit Efficiency",
            "ylim": ylim,
            "yticks": yticks,
        },
        "purity_pt": {
            "bins": pt_bins,
            "xlabel": "pT (GeV)",
            "ylabel": "Hit Purity",
            "ylim": ylim,
            "yticks": yticks,
        },
        "eff_cos": {
            "bins": cos_bins,  # 假设cos_bins已在外部定义
            "xlabel": "cos(θ)",
            "ylabel": "Hit Efficiency",
            "ylim": ylim,
            "yticks": yticks,
        },
        "purity_cos": {
            "bins": cos_bins,
            "xlabel": "cos(θ)",
            "ylabel": "Hit Purity",
            "ylim": ylim,
            "yticks": yticks,
        },
        "eff_phi": {
            "bins": phi_bins,
            "xlabel": "φ",
            "ylabel": "Hit Efficiency",
            "ylim": ylim,
            "yticks": yticks,
        },
        "purity_phi": {
            "bins": phi_bins,
            "xlabel": "φ",
            "ylabel": "Hit Purity",
            "ylim": ylim,
            "yticks": yticks,
        }
    }

    return configs.get(data_type, {})