import pybes3 as p3
import joblib
import os

def load_evt(trad_file, ml_file):
    fTrad = p3.open(trad_file)
    evtTrad = fTrad["Event"]
    fML = p3.open(ml_file)
    evtML = fML["Event"]
    return evtTrad, evtML

def get_cache_key(evt_type="trad", track_type="Good", x_type="pT", data_type="numerator", is_charge=False):
    """
    evt_type: "trad" or "ml"
    track_type: "good" or "charge"
    x_type: "pT", "cos", "phi" or any others
    data_type: "numerator", "efficiency", "fit_efficiency", "charge" or any others
    """
    return f"{evt_type}_{track_type}_track_{x_type}_{data_type}_{is_charge}"

def cache_results(func, *args, cache_path, cache_key, **kwargs):
    
    os.makedirs(cache_path, exist_ok=True)
    cache_file = os.path.join(cache_path, f"{cache_key}.pkl")
    
    if os.path.exists(cache_file):
        print(f"Loading cached results from {cache_file}...")
        return joblib.load(cache_file)
    
    print(f"!!!!!!Cache missed for {cache_key}, computing results...")
    results = func(*args, **kwargs)
    
    joblib.dump(results, cache_file)
    print(f"Saved results to cache: {cache_file} ----------------!")
    return results