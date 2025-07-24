import awkward as ak
import pybes3 as p3
from match.matcher import Match
import numpy as np
import math
from typing import List, Optional, Tuple, Dict, Any


def total_track_metrics(evt: any) -> List[dict]:
    num_TotalRecHits = Match.get_nTotRecHits(evt)
    nHitOnMcParticle = Match.get_nHitOnMcParticle(evt)
    nHitOnRecMdcTrackWithMcParticleId = Match.get_nHitOnRecMdcTrackWithMcParticleId(evt)
    
    all_list = []
    for i in range(len(nHitOnMcParticle)):
        # print(f"\nProcessing event {i}:\nnHitOnMcParticle: {nHitOnMcParticle[i]}")
        # print(f"\nProcessing event {i}: {nHitOnRecMdcTrackWithMcParticleId[i]}")
        event_dict = {}

        if not nHitOnRecMdcTrackWithMcParticleId[i]:
            all_list.append(event_dict)
            continue
        
        for trkid, track_data in nHitOnRecMdcTrackWithMcParticleId[i].items():
            # print(f"Processing trackID {trkid} with data: {track_data}")
            event_dict[trkid] = {"Rec": {}}
            nTotalRecHits = num_TotalRecHits[i].get(trkid, 0)
            if nTotalRecHits == 0:
                continue
            rec_hits = track_data.get("Rec", {})
            for trackIndex, hit_info in rec_hits.items():
                nSharedHits = hit_info.get("nHits", 0)
                purity = nSharedHits / nTotalRecHits
                if trackIndex in nHitOnMcParticle[i]:
                    nTruthHits = nHitOnMcParticle[i][trackIndex].get("nHits", 0)
                    eff = nSharedHits / nTruthHits
                else:
                    eff = -1

                event_dict[trkid]["Rec"][trackIndex] = {
                    "nHits": nSharedHits,
                    "eff": eff,
                    "purity": purity
                }
        
        all_list.append(event_dict)
    
    return all_list

def matched_and_fake_track_metrics(evt: any) -> [List[dict], List[dict], int]:
    metrics = total_track_metrics(evt)  # 结构：[{trkid: {'Rec': {trackIndex: {'nHits': ..., 'eff': ..., 'purity': ...}}}, ...}, ...]
    matched_dict: List[Dict] = []
    fake_dict: List[Dict] = []
    fake_count = 0
    
    for i, evt_dict in enumerate(metrics):
        # print(f"\nProcessing event {i}: {evt_dict}")
        evt_matched: Dict = {}  # 存储当前事件的匹配轨迹（过滤后）
        evt_fake: Dict = {}     # 存储当前事件的假轨迹
        
        if not evt_dict:
            matched_dict.append(evt_matched)
            fake_dict.append(evt_fake)
            continue
        
        # 处理每个轨迹ID（trkid）
        for trkid, trk_data in evt_dict.items():
            rec_dict = trk_data.get('Rec', {})
            track_indices = list(rec_dict.keys())
            # print(f"Processing trackID {trkid} with trackIndices: {track_indices}")
            # 步骤1：判断是否为假轨迹（所有trackIndex都是-1）
            all_negative_one = all(idx == -1 for idx in track_indices)
            if all_negative_one:
                # print(f"    trackID {trkid} is a fake track (all trackIndices are -1).")
                fake_count += 1
                evt_fake[trkid] = trk_data
                # print(f"    Fake trackID {trkid} added to {evt_fake[trkid]}.")
                continue
            
            # 若只有一个有效trackIndex，直接保留
            if len(track_indices) == 1:
                # print(f"    trackID {trkid} has a single valid trackIndex: {track_indices[0]}.")
                evt_matched[trkid] = trk_data
            else:
                # print(f"    trackID {trkid} has multiple trackIndices")
                best_idx = max(
                    track_indices,
                    key=lambda idx: (rec_dict[idx]['eff'], rec_dict[idx]['purity'])
                )
                # print(f"    Best trackIndex for trackID {trkid} is {best_idx} with eff={rec_dict[best_idx]['eff']} and purity={rec_dict[best_idx]['purity']}.")
                evt_matched[trkid] = {'Rec': {best_idx: rec_dict[best_idx]}}
        
        matched_dict.append(evt_matched)
        fake_dict.append(evt_fake)
    
    return matched_dict, fake_dict, fake_count

def matched_and_clone_track_metrics(evt: any):
    matched_dict, _, _ = matched_and_fake_track_metrics(evt)
    updated_matched_dict = []
    clone_track_dict = []
    clone_count = 0  # 统计克隆轨迹数量
    for i, evt_dict in enumerate(matched_dict):
        # print(f"\nProcessing event {i}: {evt_dict}")
        evt_updated_matched_dict: Dict = {}
        evt_clone_track_dict: Dict = {}

        if not evt_dict:
            updated_matched_dict.append(evt_updated_matched_dict)
            clone_track_dict.append(evt_clone_track_dict)
            continue
        
        # 按trackIndex分组轨迹
        tracks_by_index = {}
        for trkid, trk_data in evt_dict.items():
            # 从'Rec'中获取trackIndex（每个匹配轨迹只有一个trackIndex）
            rec_dict = trk_data.get('Rec', {})
            trackIndex = next(iter(rec_dict.keys()))  # 获取唯一的trackIndex
            
            if trackIndex not in tracks_by_index:
                tracks_by_index[trackIndex] = []
            tracks_by_index[trackIndex].append({
                "trackId": trkid,
                "track": trk_data  # 存储完整的轨迹数据（包含'Rec'结构）
            })

        # 处理每个trackIndex的候选轨迹
        for trackIndex, track_candidates in tracks_by_index.items():
            if len(track_candidates) == 1:
                # print(f"Only one track candidate for trackIndex={trackIndex}, using it directly.")
                trkid = track_candidates[0]["trackId"]
                evt_updated_matched_dict[trkid] = track_candidates[0]["track"]
            else:
                # 多个候选轨迹，选择最优的作为匹配轨迹，其余作为克隆轨迹
                # 按eff和purity排序选择最优轨迹
                # print(f"Multiple track candidates for trackIndex={trackIndex}!!!")
                best_candidate = max(
                    track_candidates,
                    key=lambda x: (
                        x["track"]["Rec"][trackIndex]["eff"],
                        x["track"]["Rec"][trackIndex]["purity"]
                    )
                )
                best_trkid = best_candidate["trackId"]
                # print(f"     Best candidate for trackIndex={trackIndex} is trkid={best_trkid}")
                # 添加最优轨迹到更新后的匹配轨迹
                evt_updated_matched_dict[best_trkid] = best_candidate["track"]
                
                # 其余轨迹作为克隆轨迹
                for candidate in track_candidates:
                    if candidate["trackId"] != best_trkid:
                        # print(f"     Adding clone track for trkid={candidate['trackId']}")
                        trkid = candidate["trackId"]
                        clone_count += 1
                        evt_clone_track_dict[trkid] = candidate["track"]
        
        updated_matched_dict.append(evt_updated_matched_dict)
        clone_track_dict.append(evt_clone_track_dict)
    
    return updated_matched_dict, clone_track_dict, clone_count

def good_and_fake_track_metrics(evt: any, store_status: bool = True) -> [List[Dict[int, Dict]], List[Dict[int, Dict]], int, int]:
    
    PID_TO_INDEX_MAPPING = {
        11: 0, -11: 0,  # e+, e- -> 0
        13: 1, -13: 1,  # μ+, μ- -> 1
        211: 2, -211: 2, # π+, π- -> 2
        321: 3, -321: 3, # K+, K- -> 3
        2212: 4, -2212: 4 # p, p-bar -> 4
    }
    _, fake_track_dict, fake_count = matched_and_fake_track_metrics(evt)
    updated_matched_dict, _, _= matched_and_clone_track_metrics(evt)
    nHitOnMcParticle_with_MC = Match.get_nHitOnMcParticle_with_MC(evt)
    all_nHitOnMcParticle = Match.get_all_nHitOnMcParticle(evt)

    if store_status:
        recMdcKalTrack = evt["TRecEvent/m_recMdcKalTrackCol"].array()

    good_track_dict: List[Dict[int, Dict]] = []
    # fake_track_dict: List[Dict[int, Dict]] = []
    good_count = 0
    # fake_count = 0

    for i, evt_dict in enumerate(updated_matched_dict):
        # print(f"\nProcessing event {i}: {evt_dict}")
        evt_good_track_dict: Dict[int, Dict] = {}
        # evt_fake_track_dict: Dict[int, Dict] = {}
        if store_status:
            stat = recMdcKalTrack[i].m_stat

        if not evt_dict:
            good_track_dict.append(evt_good_track_dict)
            # fake_track_dict.append(evt_fake_track_dict)
            continue

        for trkid, trk_data in evt_dict.items():
            rec_dict = trk_data.get('Rec', {})
            trackIndex = next(iter(rec_dict.keys()))
            metrics_data = rec_dict[trackIndex]

            nhits = metrics_data["nHits"]
            eff = metrics_data["eff"]
            purity = metrics_data["purity"]

            # 如果存在，正常获取pid并判断
            pid = nHitOnMcParticle_with_MC[i][trackIndex]["Mc"]["pid"]
            pid_mapping_loc = PID_TO_INDEX_MAPPING.get(pid, 2)

            # 构建基础轨迹信息（Rec内部不含status）
            track_rec_info = {
                'Rec': {
                    trackIndex: {"nHits": nhits, "eff": eff, "purity": purity}
                }
            }

            # 若需要存储status，将其添加到与Rec同级
            if store_status:
                status = stat[trkid][0][pid_mapping_loc]
                track_rec_info["status"] = int(status)  # status与Rec同级

            # 好坏轨迹判断
            if eff > 0.3 and purity > 0.60:
                good_count += 1
                evt_good_track_dict[trkid] = track_rec_info
                # print(f" TrackID {trkid} is a good track with eff={eff}, purity={purity}, status={status}")
            else:
                fake_count += 1
                fake_track_dict[i][trkid] = track_rec_info
                # print(f" TrackID {trkid} is a fake track with eff={eff}, purity={purity}, status={status}")

        good_track_dict.append(evt_good_track_dict)
        # fake_track_dict.append(evt_fake_track_dict)

    return good_track_dict, fake_track_dict, good_count, fake_count




# Finder for charge-matched tracks (recMdcTrack)
def mdc_good_charge_track_metrics(evt: any, store_status: bool = True) -> List[dict]:
    good_matched_dict, _, _, _ = good_and_fake_track_metrics(evt, store_status=store_status)  
    mc_data = Match.get_nHitOnMcParticle_with_MC(evt, min_hits=7)
    recMdcTrack = evt["TRecEvent/m_recMdcTrackCol"].array()

    good_charge_count = 0
    wrong_charge_count = 0
    good_charge_track_dict = []
    for i, (evt_good_matched_dict, evt_mdc_dict, evt_mc_dict) in enumerate(zip(good_matched_dict, recMdcTrack, mc_data)):
        evt_good_charge_dict = {}
        if not evt_good_matched_dict:
            good_charge_track_dict.append(evt_good_charge_dict)
            continue
        
        evt_helix = evt_mdc_dict.m_helix
        kinematics = p3.parse_helix(evt_helix)
        evt_charge = kinematics.charge
        px = kinematics.px
        py = kinematics.py
        pz = kinematics.pz
        m_p, m_pT, _, _ = Match.compute_kinematics(px, py, pz)
        # trkid_to_index = {trk: idx for idx, trk in enumerate(evt_trkid)}

        for trkid, track_list in evt_good_matched_dict.items():
            # print(f"*good_charge_track_metrics -> {track_list[0]}")
            trackIndex = next(iter(track_list[0]))
            mc_charge = evt_mc_dict[trackIndex]["charge"]
            rec_charge = int(evt_charge[trkid])

            if mc_charge == rec_charge:
                good_charge_count += 1
                evt_good_charge_dict[trkid] = {
                    "track": track_list[0], 
                    "kinematics": {
                        "px": float(px[trkid]),
                        "py": float(py[trkid]),
                        "pz": float(pz[trkid]),
                        "pT": float(m_pT[trkid]),
                        "p": float(m_p[trkid]),
                        "charge": rec_charge
                    },
                    "helix": {
                        "dr": float(evt_helix[trkid][0]),
                        "phi0": float(evt_helix[trkid][1]),
                        "kappa": float(evt_helix[trkid][2]),
                        "dz": float(evt_helix[trkid][3]),
                        "tanl": float(evt_helix[trkid][4]),
                    }
                }
            else:
                wrong_charge_count += 1
                # print(f"Event {i}: {evt_good_matched_dict}. Trkid {trkid} has wrong charge: MC={mc_charge}, Rec={rec_charge}, pT={m_pT[trkid]}")

        good_charge_track_dict.append(evt_good_charge_dict)

    return good_charge_track_dict, good_charge_count, wrong_charge_count

# Fitter for charge-matched tracks (recMdcKalTrack)
def kal_good_charge_track_metrics(evt: any) -> List[dict]:
    
    PID_TO_INDEX_MAPPING = {
        11: 0, -11: 0,  # e+, e- -> 0
        13: 1, -13: 1,  # μ+, μ- -> 1
        211: 2, -211: 2, # π+, π- -> 2
        321: 3, -321: 3, # K+, K- -> 3
        2212: 4, -2212: 4 # p, p-bar -> 4
    }

    good_matched_dict, _, _, _ = good_and_fake_track_metrics(evt)
    mc_data = Match.get_nHitOnMcParticle_with_MC(evt, min_hits=7)
    recMdcKalTrack = evt["TRecEvent/m_recMdcKalTrackCol"].array()

    good_charge_count = 0
    wrong_charge_count = 0
    good_charge_track_dict = []
    for i, (evt_good_matched_dict, evt_kal_dict, evt_mc_dict) in enumerate(zip(good_matched_dict, recMdcKalTrack, mc_data)):   
       
        evt_good_charge_dict = {}
        if not evt_good_matched_dict:
            good_charge_track_dict.append(evt_good_charge_dict)
            continue

        evt_helix = evt_kal_dict.m_zhelix_e
        evt_trkid = evt_kal_dict.m_trackId
        
        kinematics = p3.parse_helix(evt_helix)
        evt_charge = kinematics.charge
        
        px = kinematics.px
        py = kinematics.py
        pz = kinematics.pz
        m_p, m_pT, _, _ = Match.compute_kinematics(px, py, pz)
        
        trkid_to_index = {trk: idx for idx, trk in enumerate(evt_trkid)}
        for trkid, track_list in evt_good_matched_dict.items():
            trackIndex = next(iter(track_list[0]))
            mc_charge = evt_mc_dict[trackIndex]["charge"]
            # rec_charge = int(evt_charge[trkid])
            charge_index = trkid_to_index[trkid]
            rec_charge = int(evt_charge[charge_index])
            status = track_list[0][trackIndex]["status"]
            # print(f"status: {status}")

            if mc_charge == rec_charge and status == 0:
                # print("matched!!!")
                good_charge_count += 1  # Increment counter
                evt_good_charge_dict[trkid] = {
                    "track": track_list[0], 
                    "kinematics": {
                        "px": float(px[trkid]),
                        "py": float(py[trkid]),
                        "pz": float(pz[trkid]),
                        "pT": float(m_pT[trkid]),
                        "p": float(m_p[trkid]),
                        "charge": rec_charge
                    },
                    "helix": {
                        "dr": float(evt_helix[trkid][0]),
                        "phi0": float(evt_helix[trkid][1]),
                        "kappa": float(evt_helix[trkid][2]),
                        "dz": float(evt_helix[trkid][3]),
                        "tanl": float(evt_helix[trkid][4]),
                    }
                }
            else:
                # print("wrong charge!!!")
                wrong_charge_count += 1

        good_charge_track_dict.append(evt_good_charge_dict)

    return good_charge_track_dict, good_charge_count, wrong_charge_count


def combined_hit_eff(evt: any) -> [float, float]:
    """
    Calculate the hit efficiency for the track
    
    Return:
        hit efficiency: in %
        hit efficiency error: in %
    """
    nHitOnRecMdcTrackWithMcParticleId = Match.get_nHitOnRecMdcTrackWithMcParticleId(evt)
    nHitOnMcParticle = Match.get_nHitOnMcParticle(evt)
    
    eff_list = []
    eff_err_list = []
    for i in range(len(nHitOnRecMdcTrackWithMcParticleId)):
        if nHitOnRecMdcTrackWithMcParticleId[i] != {}:
            for trkid, gid_dict in nHitOnRecMdcTrackWithMcParticleId[i].items():
                for gid, nSharedHits in gid_dict.items():
                    nTruthHits = nHitOnMcParticle[i][gid]
                    eff = nSharedHits / nTruthHits if nTruthHits > 0 else 0
                    eff_list.append(eff*100.)
                    
                    eff_err = math.sqrt(eff * (1 - eff) / nTruthHits) if nTruthHits > 0 else 0
                    eff_err_list.append(eff_err*100.)
                    
    combined_eff = sum(eff_list) / len(eff_list) if len(eff_list) > 0 else 0
    combined_eff_err = math.sqrt(sum(eff_err_list)) / len(eff_err_list) if len(eff_err_list) > 0 else 0
                             
    return combined_eff, combined_eff_err

def combined_hit_purity(evt: any) -> [float, float]:
    """
    Calculate the combined hit purity for the track

    Return:
        hit efficiency: in %
        hit efficiency error: in %
    """
    
    nHitOnRecMdcTrackWithMcParticleId = Match.get_nHitOnRecMdcTrackWithMcParticleId(evt)
    num_TotalRecHits = Match.get_nTotRecHits(evt)
    
    purity_list = []
    purity_err_list = []
    for i in range(len(nHitOnRecMdcTrackWithMcParticleId)):
        if nHitOnRecMdcTrackWithMcParticleId[i] != {}:
            for trkid, gid_dict in nHitOnRecMdcTrackWithMcParticleId[i].items():
                nTotalRecHits = num_TotalRecHits[i][trkid]
                for gid, nSharedHits in gid_dict.items():
                    purity = nSharedHits / nTotalRecHits if nTotalRecHits > 0 else 0
                    purity_list.append(purity*100.)
                    
                    purity_err = math.sqrt(purity * (1 - purity) / nTotalRecHits) if nTotalRecHits > 0 else 0
                    purity_err_list.append(purity_err*100.)

    combined_purity = sum(purity_list) / len(purity_list) if len(purity_list) > 0 else 0
    combined_purity_err = math.sqrt(sum(purity_err_list)) / len(purity_err_list) if len(purity_err_list) > 0 else 0

    return combined_purity, combined_purity_err

# filtered incompletely matched events compared with nHitOnMcParticle
def matched_track_metrics(evt: any) -> List[dict]:

    updated_matched_dict, _ = clone_track_metrics(evt)
    nHitOnMcParticle = Match.get_nHitOnMcParticle(evt)

    good_matched_dict = []
    incompletely_matched_dict = []

    for evt_index, (matched_dict, mc_dict) in enumerate(zip(updated_matched_dict,nHitOnMcParticle)):
        print(f"\nProcessing event {evt_index}: {matched_dict}")
        if not matched_dict:
            good_matched_dict.append({})
            continue
        
        matched_indices = set()
        for trkid, track_list in matched_dict.items():
            for track in track_list:
                t_trackIndex = next(iter(track))
                matched_indices.add(t_trackIndex)

        mc_indices = set(mc_dict.keys())
        print(f"MC trackIndex: {mc_indices}")
        for idx in mc_indices:
            pid = mc_dict[idx]["pid"] if idx in mc_dict else "N/A"  # 确保 idx 存在
            nHits =  mc_dict[idx]["nHits"] if idx in mc_dict else "N/A"
            print(f"  trackIndex: {idx}, pid: {pid}, nhits: {nHits}")
        print(f"Matched trackIndex: {matched_indices}")
        

        if matched_indices == mc_indices:
            good_matched_dict.append(matched_dict)
            print("trackIndex matches MC trackIndex, added to good_matched_dict")
        else:
            good_matched_dict.append({})
            incompletely_matched_dict.append(matched_dict)
            print(f"trackIndex does not match MC trackIndex, added to incompletely_matched_dict")
    
    return good_matched_dict, incompletely_matched_dict

if __name__ == "__main__":
    
    # filename = "/sharefs/bes/lyqian1220/fit/double_test/results_0603/run1/double_500.rec"
    # filename = "/sharefs/bes/lyqian1220/fit/results_check_kal/single_11_ml_1w.rec"
    # filename = "/sharefs/bes/lyqian1220/fit/four_test/four_trad_1k.rec" #no noise
    # filename = "/sharefs/bes/lyqian1220/fit/results_check_kal/single_11_trad_1w.rec"
    filename = "/sharefs/bes/lyqian1220/fit/four_test/four_trad_1k.rec"
    # filename = "/sharefs/bes/lyqian1220/fit/results_check_kal/single_11_trad_2k.rec"
    

    f = p3.open(f"{filename}")
    evt = f["Event"]
    
    # all_list = total_track_metrics(evt)
    # print("all_list:", all_list)

    matched_dict, fake_dict, fake_count1 = matched_and_fake_track_metrics(evt)
    # print("matched_dict:", matched_dict)
    print("fake_dict1:", type(fake_dict))
    # print("fake_count1:", fake_count1)


    updated_match_dict, clone_dict, clone_count = matched_and_clone_track_metrics(evt)
    print("clone_dict:", type(clone_dict))
    print("clone_count:", clone_count)


    # good_dict, fake_dict, good_count, fake_count2 = good_and_fake_track_metrics(evt)  
    # print("good_dict:", good_dict)
    # print("fake_dict2:", fake_dict)
    # print("fake_count2:", fake_count2)
    # print("good_count:", good_count)


    # mdc_good_charge_track_metrics, good_charge_count, wrong_charge_count = mdc_good_charge_track_metrics(evt)
    # print("good_charge_track_metrics_with_recMdc:", good_charge_track_metrics_with_recMdc)
    # print("good_charge_count:", good_charge_count)
    # print("wrong_charge_count:", wrong_charge_count)


    ## Function six to get good charge track metrics with recKal
    # kal_good_charge_track_metrics, good_charge_count, wrong_charge_count = kal_good_charge_track_metrics(evt)
    # print("good_charge_track_metrics_with_recKal_charge:", good_charge_track_metrics_with_recKal_charge)
    # print("matched_kal_count:", good_charge_count)  
    # print("wrong_charge_track:", wrong_charge_count)  

    
