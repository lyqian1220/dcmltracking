import numpy as np
from match import metrics
from match.matcher import Match
from performance import hit
from performance.initializer import cache_results, load_evt
import os

def load_mc_dict(evt, cache_path, min_hits=7):
    mc_cache_key = "mc_dict"
    mc_dict = cache_results(
        Match.get_nHitOnMcParticle_with_MC,
        evt, min_hits=min_hits,
        cache_path=cache_path,
        cache_key=mc_cache_key
    )
    return mc_dict

def load_tracks_info(evt, evtlabel, track_type, cache_path):
    if track_type == "Mdc":
        func = Match.get_recTrkMatchedWithMdcInfo
        cache_key = f"Mdc_dict_{evtlabel}"  # evt可区分trad/ml
    elif track_type == "Kal":
        func = Match.get_recTrkMatchedWithKalInfo
        cache_key = f"Kal_dict_{evtlabel}"  # evt可区分trad/ml
    else:
        raise ValueError(f"不支持的轨迹类型: {track_type}")
    
    return cache_results(
        func,
        evt,
        cache_path=cache_path,
        cache_key=cache_key
    )

def load_good_and_fake_tracks(evt, evtlabel="trad", store_status=True, cache_path=None):
    """加载好轨迹/假轨迹数据并缓存"""
    cache_key = f"good_and_fake_track_metrics_{evtlabel}_status_{store_status}"
    good_track_dict, fake_track_dict, good_count, fake_count = cache_results(
        metrics.good_and_fake_track_metrics,
        evt,
        store_status=store_status,
        cache_path=cache_path,
        cache_key=cache_key
    )
    return good_track_dict, fake_track_dict, good_count, fake_count

def load_clone_tracks(evt, evtlabel="trad", cache_path=None):
    """加载克隆轨迹数据并缓存"""
    cache_key = f"matched_and_clone_track_metrics_{evtlabel}"
    _, clone_dict, clone_count = cache_results(
        metrics.matched_and_clone_track_metrics,
        evt,
        cache_path=cache_path,
        cache_key=cache_key
    )
    return clone_dict, clone_count

def load_hit_violin_data(mc_dict, good_track_dict_trad, good_track_dict_ml, mdc_track_dict_trad, mdc_track_dict_ml, cache_path):
    if not cache_path or not isinstance(cache_path, (str, bytes, os.PathLike)):
        raise ValueError(f"无效的 cache_path: {cache_path}，必须是有效的路径字符串")
    cache_key = "hit_violin_data"
    hit_violin_data = cache_results(
        hit.get_hit_violin_data,
        mc_dict=mc_dict,
        good_track_dict_trad=good_track_dict_trad,
        good_track_dict_ml=good_track_dict_ml,
        mdc_track_dict_trad=mdc_track_dict_trad,
        mdc_track_dict_ml=mdc_track_dict_ml,
        cache_path=cache_path,
        cache_key=cache_key
    )
    return hit_violin_data

def load_all_data(file_trad, file_ml, cache_path):

    evtTrad, evtML = load_evt(file_trad, file_ml)
    mc_dict = load_mc_dict(evtTrad, cache_path)
    
    # 3. 加载Mdc/Kal轨迹信息（传统方法和ML方法）
    track_mdc_dict_trad = load_tracks_info(evtTrad, evtlabel="trad", track_type="Mdc", cache_path=cache_path)
    track_mdc_dict_ml = load_tracks_info(evtML, evtlabel="ml", track_type="Mdc", cache_path=cache_path)
    track_kal_dict_trad = load_tracks_info(evtTrad, evtlabel="trad", track_type="Kal", cache_path=cache_path)
    track_kal_dict_ml = load_tracks_info(evtML, evtlabel="ml", track_type="Kal", cache_path=cache_path)

    # 4. 加载好轨迹/假轨迹（带状态和不带状态）
    good_track_dict_trad, fake_track_dict_trad, good_count_trad, fake_count_trad = load_good_and_fake_tracks(evtTrad, evtlabel="trad", store_status=True, cache_path=cache_path)
    good_track_dict_ml, fake_track_dict_ml, good_count_ml, fake_count_ml = load_good_and_fake_tracks(evtML, evtlabel="ml", store_status=True, cache_path=cache_path)

    good_track_dict_trad_nostatus, fake_track_dict_trad_nostatus, good_count_trad_nostatus, fake_count_trad_nostatus = load_good_and_fake_tracks(evtTrad, evtlabel="trad", store_status=False, cache_path=cache_path)
    good_track_dict_ml_nostatus, fake_track_dict_ml_nostatus, good_count_ml_nostatus, fake_count_ml_nostatus = load_good_and_fake_tracks(evtML, evtlabel="ml", store_status=False, cache_path=cache_path)

    # 5. 加载克隆轨迹
    clone_dict_trad, clone_count_trad = load_clone_tracks(evtTrad, evtlabel="trad", cache_path=cache_path)
    clone_dict_ml, clone_count_ml = load_clone_tracks(evtML, evtlabel="ml", cache_path=cache_path)

    hit_violin_data = load_hit_violin_data(
        mc_dict=mc_dict,
        good_track_dict_trad=good_track_dict_trad,
        good_track_dict_ml=good_track_dict_ml,
        mdc_track_dict_trad=track_mdc_dict_trad,
        mdc_track_dict_ml=track_mdc_dict_ml,
        cache_path=cache_path
    )

    return {
        "evt": {
            "trad": evtTrad, "ml": evtML
        },
        "mc_dict": mc_dict,
        "track_mdc_info_dict": {"trad": track_mdc_dict_trad, "ml": track_mdc_dict_ml},
        "track_kal_info_dict": {"trad": track_kal_dict_trad, "ml": track_kal_dict_ml},
        "good_track_dict": {
            "status": {"trad": good_track_dict_trad, "ml": good_track_dict_ml},
            "nostatus": {"trad": good_track_dict_trad_nostatus, "ml": good_track_dict_ml_nostatus}
        },
        "fake_track_dict": {
            "status": {"trad": fake_track_dict_trad, "ml": fake_track_dict_ml},
            "nostatus": {"trad": fake_track_dict_trad_nostatus, "ml": fake_track_dict_ml_nostatus}
        },
        "clone_track_dict": {
            "trad": clone_dict_trad, "ml": clone_dict_ml
        },
        "hit_violin_data": hit_violin_data,
    }