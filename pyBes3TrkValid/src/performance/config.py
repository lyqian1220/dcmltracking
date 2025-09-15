import numpy as np

xvar_configs = {
    "pT": {
        "bins": np.linspace(0.15, 1.5, 11),
        "xlabel": r"$p_T$ [GeV/$c$]",
    },
    "cos": {
        "bins": np.linspace(-0.93, 0.93, 11),
        "xlabel": r"$\cos(\theta)$",
    },
    "phi": {
        "bins": np.linspace(-np.pi, np.pi, 13),
        "xlabel": r"$\phi$ [rad]",
    },
}
def resolution_config(param_name):
    """Return configuration for histogram bins based on param_name."""
    # 所有参数的配置，不再区分Mdc和Kal
    configs = {
        "dr": {
            "range_min": -0.25, 
            "range_max": 0.25, 
            "num_bins": 100,
            "diff_range_min": -0.1, 
            "diff_range_max": 0.1, 
            "diff_num_bins": 100,
            "xlabel": "[cm]"
        },
        "phi0": {
            "range_min": -1.0, 
            "range_max": 7.0, 
            "num_bins": 100,
            "diff_range_min": -0.015, 
            "diff_range_max": 0.015, 
            "diff_num_bins": 100,
            "xlabel": "[rad]"
        },
        "kappa": {
            "range_min": -10.0, 
            "range_max": 10.0, 
            "num_bins": 100,
            "diff_range_min": -0.1, 
            "diff_range_max": 0.1, 
            "diff_num_bins": 100,
            "xlabel": "[GeV⁻¹]"
        },
        "dz": {
            "range_min": -4.0, 
            "range_max": 4.0, 
            "num_bins": 100,
            "diff_range_min": -1.0, 
            "diff_range_max": 1.0, 
            "diff_num_bins": 100,
            "xlabel": "[cm]"
        },
        "tanl": {
            "range_min": -4.0, 
            "range_max": 4.0, 
            "num_bins": 100,
            "diff_range_min": -0.04, 
            "diff_range_max": 0.04, 
            "diff_num_bins": 100,
            "xlabel": ""
        },
        "px": {
            "range_min": -2.0, 
            "range_max": 2.0, 
            "num_bins": 100,
            "diff_range_min": -0.02, 
            "diff_range_max": 0.02, 
            "diff_num_bins": 100,
            "xlabel": r"[GeV/$c$]"
        },
        "py": {
            "range_min": -2.0, 
            "range_max": 2.0, 
            "num_bins": 100,
            "diff_range_min": -0.03, 
            "diff_range_max": 0.03, 
            "diff_num_bins": 100,
            "xlabel": r"[GeV/$c$]"
        },
        "pz": {
            "range_min": -3.0, 
            "range_max": 3.0, 
            "num_bins": 100,
            "diff_range_min": -0.03, 
            "diff_range_max": 0.03, 
            "diff_num_bins": 100,
            "xlabel": r"[GeV/$c$]"
        },
        "pT": {
            "range_min": 0.0, 
            "range_max": 2.0, 
            "num_bins": 100,
            "diff_range_min": -0.05, 
            "diff_range_max": 0.05, 
            "diff_num_bins": 100,
            "xlabel": r"[GeV/$c$]"
        },
        "p": {
            "range_min": 0.0, 
            "range_max": 5.0, 
            "num_bins": 100,
            "diff_range_min": -0.04, 
            "diff_range_max": 0.04, 
            "diff_num_bins": 100,
            "xlabel": r"[GeV/$c$]"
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
            "diff_range_min": -0.12, 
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
            "range_min": -10.0, 
            "range_max": 10.0, 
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
    # pt_bins = np.array([0.15, 0.35, 0.55, 0.75, 0.95, 1.15, 1.35, 1.55])
    pt_bins = np.linspace(start=0.15, stop=1.55, num=11, endpoint=True)
    cos_bins = np.array([-0.93, -0.8, -0.6, -0.4, -0.2, 0.0, 0.2, 0.4, 0.6, 0.8, 0.93])
    phi_bins = np.linspace(-np.pi, np.pi, 11)
    
    configs = {
        "eff_pt": {
            "bins": pt_bins,  # 假设pt_bins已在外部定义
            "xlabel": r"$p_T$ [GeV]",
            "ylabel": "Hit Efficiency",
            "ylim": ylim,
            "yticks": yticks,
        },
        "purity_pt": {
            "bins": pt_bins,
            "xlabel": r"$p_T$ [GeV]",
            "ylabel": "Hit Purity",
            "ylim": (0.9, 1.02),
            "yticks": np.arange(0.9, 1.02, 0.02),
        },
        "eff_cos": {
            "bins": cos_bins,  # 假设cos_bins已在外部定义
            "xlabel": r"cos$θ$",
            "ylabel": "Hit Efficiency",
            "ylim": ylim,
            "yticks": yticks,
        },
        "purity_cos": {
            "bins": cos_bins,
            "xlabel": r"cos$θ$",
            "ylabel": "Hit Purity",
            "ylim": (0.9, 1.02),
            "yticks": np.arange(0.9, 1.02, 0.02),
        },
        "eff_phi": {
            "bins": phi_bins,
            "xlabel": r"$φ$",
            "ylabel": "Hit Efficiency",
            "ylim": ylim,
            "yticks": yticks,
        },
        "purity_phi": {
            "bins": phi_bins,
            "xlabel": r"$φ$",
            "ylabel": "Hit Purity",
            "ylim": ylim,
            "yticks": yticks,
        }
    }

    return configs.get(data_type, {})



# 1. Define particle symbols in LaTeX format
#    Special handling for proton (p) with overline for negative charge
particle_types = {
    'e': r'$e$',          # Electron
    'muon': r'$\mu$',     # Muon
    'pi': r'$\pi$',       # Pion
    'K': r'$K$',          # Kaon
    'p': r'$p$'           # Proton (base symbol)
}

# 2. Define charge symbols with special case for proton
charge_types = {
    'positive': {
        'default': r'$^+$',    # Standard positive charge for most particles
        'p': r''             # No symbol for positive proton
    },
    'negative': {
        'default': r'$^-$',    # Standard negative charge for most particles
        'p': r'$\overline{p}$'  # Overline for antiproton (negative proton)
    }
}

# 3. Generate complete data_type string with configurable category
def get_data_type(data_type, particle_type, charge):
    """
    Generate formatted data_type string with configurable category, particle symbol and charge
    
    Parameters:
        particle_category: Category of particle, e.g., "SingleParticle", "MultiParticle"...
        particle: Particle type, choose from: 'e', 'muon', 'pi', 'K', 'p'
        charge: Charge type, choose from: 'positive', 'negative'
    
    Returns:
        Formatted string with LaTeX syntax for proper rendering
    """
    # Validate particle input
    if particle_type not in particle_types:
        raise ValueError(f"Particle type {particle} not supported. Choose from: {list(particle_types.keys())}")
    
    # Validate charge input
    if charge not in charge_types:
        raise ValueError(f"Charge type {charge} not supported. Choose from: {list(charge_types.keys())}")

    # Get appropriate charge symbol (special case for proton)
    if particle_type == 'p':
        charge_type = charge_types[charge]['p']
    else:
        charge_type = charge_types[charge]['default']
    
    # Combine components: category + particle symbol + charge symbol
    if particle_type == 'p' and charge == 'negative':
        # For antiproton, use the overline symbol directly
        return f"{data_type} {charge_types[charge][particle_type]}"
    else:
        # For other particles, combine base symbol and charge
        return f"{data_type} {particle_types[particle_type]}{charge_type}"