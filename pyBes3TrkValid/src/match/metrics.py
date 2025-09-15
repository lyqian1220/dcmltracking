
import pybes3 as p3
from src.match.matcher import Match
from typing import List, Dict, Any


def total_track_metrics(evt, min_hits, rec_dict):

    num_TotalRecHits = Match.get_nTotRecHits(evt)
    mc_dict = Match.get_mc_dict(evt, min_hits, particle_id=[], get_info=False)
    
    all_list = []
    for i in range(len(mc_dict)):
        # print(f"Processing event {i}:\nmc_dict: {mc_dict[i]}")
        # print(f"rec_dict: {rec_dict[i]}")
        event_dict = {}
        if not rec_dict[i] or not mc_dict[i]:
            # print("total_track_metrics->no rec tracks matched!!!")
            all_list.append(event_dict)
            continue

        for trkid, track_data in rec_dict[i].items():
            # print(f"Processing trackID {trkid} : {track_data}")
            event_dict[trkid] = {"Rec": {}}
            # because nHitOnRecMdcTrackWithMcParticleId not fitered by min_hits,but num_TotalRecHits has fitered
            nTotalRecHits = num_TotalRecHits[i][trkid]

            rec_hits = track_data.get("Rec", {})
            for trackIndex, hit_info in rec_hits.items():
                # print(f"  Processing trackIndex {trackIndex} with hit_info: {hit_info}")
                nSharedHits = hit_info.get("nHits", 0)
                # print(f"  purity: {nSharedHits} / {nTotalRecHits}")
                purity = nSharedHits / nTotalRecHits
                if trackIndex in mc_dict[i]:
                    nTruthHits = mc_dict[i][trackIndex].get("nHits", 0)
                    eff = nSharedHits / nTruthHits
                else:
                    eff = -1
                    # print(f"Warning: trackIndex {trackIndex} not found in mc_dict or not noise.")

                event_dict[trkid]["Rec"][trackIndex] = {
                    "nHits": nSharedHits,
                    "eff": eff,
                    "purity": purity
                }

        # print(f"event_dict: {event_dict}")
        all_list.append(event_dict)
    
    return all_list

# 分母为matched的dict
def matched_and_fake_track_metrics(evt, min_hits, particle_id, rec_dict):
    # metrics = total_track_metrics(evt, min_hits, nHitOnMcParticle, nHitOnRecMdcTrackWithMcParticleId)  # 结构：[{trkid: {'Rec': {trackIndex: {'nHits': ..., 'eff': ..., 'purity': ...}}}, ...}, ...]
    metrics = total_track_metrics(evt, min_hits, rec_dict)
    mc_dict_filtered = Match.get_mc_dict(evt, min_hits, particle_id, get_info=False) # 结构：[{trackIndex: {'pid': ..., 'charge': ..., 'nHits': ...}}, ...]
    matched_dict = []
    fake_dict = []
    fake_count = 0
    
    for i, evt_dict in enumerate(metrics):
        # print(f"\nProcessing event {i}: {evt_dict}")
        # print("mc_dict:", mc_dict[i])
        # print("mc_dict_filtered:", mc_dict_filtered[i])

        evt_matched ={}
        evt_fake = {}
        
        if not evt_dict or not mc_dict_filtered[i]:
            # print("matched_and_fake_track_metrics->no matched tracks!!! or no mc tracks!!!")
            matched_dict.append(evt_matched)
            fake_dict.append(evt_fake)
            continue
        
        valid_mc_indices = set(mc_dict_filtered[i].keys())
        # print("valid_mc_indices:", valid_mc_indices)
        
        for trkid, trk_data in evt_dict.items():
            rec_dict = trk_data.get('Rec', {})
            track_indices = list(rec_dict.keys())
            # print(f"Processing trackID {trkid} with trackIndices: {track_indices}")
            # 步骤1：判断是否为假轨迹（所有trackIndex都是-1）
            all_negative_one = all(idx == -1 for idx in track_indices)
            if all_negative_one:
                # print(f"Fake track!!! > trackID {trkid}.")
                fake_count += 1
                evt_fake[trkid] = trk_data
                continue
            
            if len(track_indices) == 1:
                # print(f"Single index!!!.")
                selected_idx = track_indices[0]
                if selected_idx in valid_mc_indices:
                    # print(f"    matched mc trackIndex")
                    evt_matched[trkid] = {
                        'Rec': {selected_idx: rec_dict[selected_idx]}
                    }
                
            else:
                # print(f"Multiple indices!!!.")

                qualified_indices = [
                    idx for idx in track_indices 
                    if rec_dict[idx].get('purity', 0) > 0.5 and rec_dict[idx].get('nHits', 0) >= min_hits
                ]
                # print(f"    qualified_indices with purity > 0.5: {qualified_indices}")
                if not qualified_indices:
                    # print(f"    no indices with purity > 0.5")
                    continue
                
                if qualified_indices[0] in valid_mc_indices:
                    # print(f"    trackID {trkid} selected index {qualified_indices[0]} with purity {rec_dict[qualified_indices[0]]['purity']}")
                    evt_matched[trkid] = {
                        'Rec': {qualified_indices[0]: rec_dict[qualified_indices[0]]}
                    }

        # print("==========================")
        # print(f"Matched Dict Type: {type(evt_matched)}")
        matched_dict.append(evt_matched)
        fake_dict.append(evt_fake)
    return matched_dict, fake_dict, fake_count

def filter_mc_by_matched_tracks(evt, matched_dict, min_hits, particle_id):
    mc_dict_filtered_with_info = Match.get_mc_dict(evt, min_hits, particle_id, get_info=True)
    filtered_mc_dict = []
    
    for evt_idx, (evt_matched, evt_mc_filtered) in enumerate(zip(matched_dict, mc_dict_filtered_with_info)):
        # print(f"\nProcessing event {evt_idx}: {evt_matched}")
        # print("mc_dict_filtered:", evt_mc_filtered)
        if not evt_matched or not evt_mc_filtered:
            # print("filter_mc_by_matched_tracks->no matched tracks or no mc tracks!!!")
            filtered_mc_dict.append({})
            continue

        current_filtered_mc = {}
        matched_track_indices = set()
        for trkid, trk_data in evt_matched.items():
            rec_info = trk_data.get('Rec', {})
            track_indices = list(rec_info.keys())
            matched_track_indices.update(track_indices)
        # print("Matched track indices:", matched_track_indices)
        
        for track_idx in matched_track_indices:
            if track_idx in evt_mc_filtered:
                current_filtered_mc[track_idx] = evt_mc_filtered[track_idx]
        
        # print("Filtered MC for current event:", current_filtered_mc)
        filtered_mc_dict.append(current_filtered_mc)
    
    return filtered_mc_dict

def matched_and_clone_track_metrics(first_matched_dict):
    # matched_dict, _, _ = matched_and_fake_track_metrics(evt, min_hits, nHitOnMcParticle, nHitOnRecMdcTrackWithMcParticleId)
    updated_matched_dict = []
    clone_track_dict = []
    clone_count = 0  # 统计克隆轨迹数量
    for i, evt_dict in enumerate(first_matched_dict):
        # print(f"\n类型: {type(evt_dict)}")
        print(f"\nProcessing event {i}: {evt_dict}")
        evt_updated_matched_dict = {}
        evt_clone_track_dict = {}

        if not evt_dict:
            print("  no matched tracks!!!")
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
        print("tracks_by_index:", tracks_by_index)

        # 处理每个trackIndex的候选轨迹
        print("Processing tracks by trackIndex...")
        for trackIndex, track_candidates in tracks_by_index.items():
            if len(track_candidates) == 1:
                print(f"Only one track candidate for trackIndex={trackIndex}, using it directly.")
                trkid = track_candidates[0]["trackId"]
                evt_updated_matched_dict[trkid] = track_candidates[0]["track"]
            else:
                print("Clone tracks???")
                best_candidate = max(
                    track_candidates,
                    key=lambda x: (
                        x["track"]["Rec"][trackIndex]["eff"],
                        x["track"]["Rec"][trackIndex]["purity"]
                    )
                )
                best_trkid = best_candidate["trackId"]
                print(f"     Best candidate for trackIndex={trackIndex} is trkid={best_trkid}")
                evt_updated_matched_dict[best_trkid] = best_candidate["track"]
                
                # 其余轨迹作为克隆轨迹
                for candidate in track_candidates:
                    if candidate["trackId"] != best_trkid:
                        print(f"     Adding clone track for trkid={candidate['trackId']}")
                        trkid = candidate["trackId"]
                        clone_count += 1
                        evt_clone_track_dict[trkid] = candidate["track"]
        # print("==========================")
        # print(f"Updated Matched Dict: {evt_updated_matched_dict}")
        print(f"Clone Track Dict: {evt_clone_track_dict}")
        updated_matched_dict.append(evt_updated_matched_dict)
        clone_track_dict.append(evt_clone_track_dict)
    
    return updated_matched_dict, clone_track_dict, clone_count

def good_and_fake_track_metrics(evt, updated_matched_dict, fake_track_dict, fake_count, filtered_mc_dict_with_info, store_status: bool = False):

    if store_status:
        recMdcKalTrack = evt["TRecEvent/m_recMdcKalTrackCol"].array()

    good_count = 0
    good_track_dict = []
    all_matched_dict = []
    for i, evt_dict in enumerate(updated_matched_dict):
        # print(f"\nProcessing event {i}: {evt_dict}")
        # print("mc_info:", filtered_mc_dict_with_info[i])
        # print(f" EventID: {event[i]}, RunID: {run[i]}")
        evt_good_track_dict = {}
        if not evt_dict:
            print("good_and_fake_track_metrics->no matched tracks!!!")
            good_track_dict.append(evt_good_track_dict)
            continue
        
        if store_status:
            stat = recMdcKalTrack[i].m_stat

        for trkid, trk_data in evt_dict.items():
            rec_dict = trk_data.get('Rec', {})
            trackIndex = next(iter(rec_dict.keys()))
            metrics_data = rec_dict[trackIndex]

            nhits = metrics_data["nHits"]
            eff = metrics_data["eff"]
            purity = metrics_data["purity"]

            pid = filtered_mc_dict_with_info[i][trackIndex]["pid"]
            pid_mapping_loc = Match.PID_TO_INDEX_MAPPING.get(pid, 2)

            track_rec_info = {
                'Rec': {
                    trackIndex: {"nHits": nhits, "eff": eff, "purity": purity}
                }
            }

            if store_status:
                status = stat[trkid][0][pid_mapping_loc]
                track_rec_info["status"] = int(status)  # status与Rec同级
                
            # 好坏轨迹判断0.05 0.66
            if eff > 0.2 :
                good_count += 1
                evt_good_track_dict[trkid] = track_rec_info
                # print(f" TrackID {trkid} is a good track with eff={eff}, purity={purity}, status={status}")
            else:
                fake_count += 1
                fake_track_dict[i][trkid] = track_rec_info
                # print(f"TrackID {trkid} is a fake track with eff={eff}, purity={purity}, status={status}")

        good_track_dict.append(evt_good_track_dict)
        all_matched_dict.append(track_rec_info)
        # fake_track_dict.append(evt_fake_track_dict)

    return good_track_dict, fake_track_dict, good_count, fake_count, all_matched_dict





if __name__ == "__main__":
    
    # filename = "/sharefs/bes/lyqian1220/fit/double_test/results_0603/run1/double_500.rec"
    # filename = "/sharefs/bes/lyqian1220/fit/results_check_kal/single_11_ml_1w.rec"
    # filename = "/sharefs/bes/lyqian1220/fit/four_test/four_trad_1k.rec" #no noise
    # filename = "/sharefs/bes/lyqian1220/fit/results_check_kal/single_11_trad_1w.rec"
    # filename = "/sharefs/bes/lyqian1220/fit/four_test/four_trad_1k.rec"
    # filename = "/sharefs/bes/lyqian1220/fit/results_check_kal/single_11_trad_2k.rec"
    #kalman
    # filename = "/sharefs/bes/lyqian1220/fitting/results_0721/kalman/single_p11_trad_new.rec"
    # filename = "/sharefs/bes/lyqian1220/fitting/results_0721/kalman/single_p11_ml_new.rec"
    import time
    start_time = time.time()
    # filename = "/sharefs/bes/lyqian1220/fit/four_test/four_trad_1k.rec"
    filename = "/sharefs/bes/lyqian1220/fitting/results_ACAT/genfit_ml_pi+.rec"
    # filename = "/sharefs/bes/lyqian1220/fitting/results_ACAT/mdc_ml_pi+.rec"
    f = p3.open(f"{filename}")
    evt = f["Event"]

    # recMdcKalTrack = evt["TRecEvent/m_recMdcKalTrackCol"].array()
    nHitOnMcParticle = Match.get_nHitOnMcParticle(evt)
    nHitOnMcParticle_MC = Match.get_nHitOnMcParticle(evt, min_hits=7, get_info=True)
    nHitOnRecMdcTrackWithMcParticleId = Match.get_nHitOnRecMdcTrackWithMcParticleId(evt)
    all_list = total_track_metrics(evt, 7, nHitOnMcParticle, nHitOnRecMdcTrackWithMcParticleId)
    # print("all_list:", all_list[1438])

    matched_dict, fake_dict, fake_count1 = matched_and_fake_track_metrics(evt, 7, nHitOnMcParticle, nHitOnRecMdcTrackWithMcParticleId)
    # print("matched_dict:", matched_dict)
    # print("fake_dict1:", fake_dict[1438])
    # print("fake_count1:", fake_count1)


    updated_match_dict, clone_dict, clone_count = matched_and_clone_track_metrics(evt, 7, nHitOnMcParticle, nHitOnRecMdcTrackWithMcParticleId)
    # print("updated_match_dict:", updated_match_dict[1212])
    # print("clone_dict:", type(clone_dict))
    # print("clone_count:", clone_count)

    # print("good and fake track metrics")
    good_dict, fake_dict, good_count, fake_count2, all_matched_dict = good_and_fake_track_metrics(evt, 7, updated_match_dict, nHitOnMcParticle, nHitOnMcParticle_MC, nHitOnRecMdcTrackWithMcParticleId, store_status=True)  

    # print("good_dict:", good_dict)
    # print("fake_dict2:", fake_dict)
    # print("fake_count2:", fake_count2)
    # print("good_count:", good_count)
    # print(len(all_matched_dict))
    # plot_eff_purity_distributions(all_matched_dict)


    # mdc_good_charge_track_metrics, good_charge_count, wrong_charge_count = mdc_good_charge_track_metrics(evt)
    # print("good_charge_track_metrics_with_recMdc:", good_charge_track_metrics_with_recMdc)
    # print("good_charge_count:", good_charge_count)
    # print("wrong_charge_count:", wrong_charge_count)


    ## Function six to get good charge track metrics with recKal
    # kal_good_charge_track_metrics, good_charge_count, wrong_charge_count = kal_good_charge_track_metrics(evt)
    # print("good_charge_track_metrics_with_recKal_charge:", good_charge_track_metrics_with_recKal_charge)
    # print("matched_kal_count:", good_charge_count)  
    # print("wrong_charge_track:", wrong_charge_count)  

    end_time = time.time()
    print(f"运行时间：{end_time - start_time:.4f} 秒")
