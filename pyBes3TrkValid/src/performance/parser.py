from argparse import ArgumentParser

def get_parser():
    ap = ArgumentParser()
    ap.add_argument(
        '--data_type', 
        type=str, 
        default="SingleParticle",
        help='Category of particle (default: SingleParticle)'
    )
    
    ap.add_argument(
        '--particle_type', 
        type=str, 
        choices=['e', 'muon', 'pi', 'K', 'p'],  # Restrict to valid particles
        default='pi',
        help='Type of particle (default: pi)'
    )
    
    ap.add_argument(
        '--particle_q', 
        type=str, 
        choices=['positive', 'negative'],  # Restrict to valid charges
        default='positive',
        help='Charge of particle (default: positive)'
    )

    ap.add_argument(
        '--particle_id', 
        type=int, 
        nargs='+',  # 允许输入一个或多个整数
        choices=[211, -211],  # 限制可选值为211和-211
        default=[211],  # 默认值设为包含211的列表
        help='Particle ID(s) to process (allowed: 211, -211; default: [211])'
    )

    ap.add_argument(
        '--root_dir', 
        type=str, 
        default="/sharefs/bes/lyqian1220/fitting/results_ACAT/",
        help='Root directory for all input files (default: /sharefs/bes/lyqian1220/fitting/results_ACAT/)'
    )
    
    # Add file name arguments (without root directory)
    ap.add_argument(
        '--file_trad', 
        type=str, 
        default="p211_1/genfit_trad_pi+_5H.rec",
        help='Relative path to traditional fitting file (default: p211_1/genfit_trad_pi+_5H.rec)'
    )
    
    ap.add_argument(
        '--file_ml', 
        type=str, 
        default="genfit_ml_pi+_5H_0p5_0p25.rec",
        help='Relative path to ML fitting file (default: genfit_ml_pi+_5H_0p5_0p25.rec)'
    )
    
    ap.add_argument(
        '--file_trad_mdc', 
        type=str, 
        default="p211_1/mdc_trad_pi+_5H.rec",
        help='Relative path to traditional MDC file (default: p211_1/mdc_trad_pi+_5H.rec)'
    )
    
    ap.add_argument(
        '--file_ml_mdc', 
        type=str, 
        default="mdc_ml_pi+_5H_0p5_0p25.rec",
        help='Relative path to ML MDC file (default: mdc_ml_pi+_5H_0p5_0p25.rec)'
    )
    
    ap.add_argument(
        '--min_hits', 
        type=int, 
        default=5,
        help='Minimum number of hits (default: 5)'
    )
    # Add other necessary arguments
    ap.add_argument(
        '--cache_root', 
        type=str, 
        default="./cache",
        help='Root directory for cache files (default: ./cache)'
    )
    
    ap.add_argument(
        '--output_pdf', 
        type=str, 
        default="results_pdf/ACAT_pi+_5H_0p5_0p25.pdf",
        help='Path to output PDF file (default: results_pdf/ACAT_pi+_5H_0p5_0p25.pdf)'
    )
    
    

    return ap