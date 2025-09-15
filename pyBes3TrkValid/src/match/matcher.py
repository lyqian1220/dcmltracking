import pybes3 as p3
from typing import List, Dict
from collections import defaultdict
import numpy as np
import awkward as ak
from particle import PDGID


class Match:

    VALID_PIDS = {11, -11, 13, -13, 211, -211, 321, -321, 2212, -2212}

    PID_TO_INDEX_MAPPING = {
        11: 0, -11: 0,  # e+, e- -> 0
        13: 1, -13: 1,  # μ+, μ- -> 1
        211: 2, -211: 2, # π+, π- -> 2
        321: 3, -321: 3, # K+, K- -> 3
        2212: 4, -2212: 4 # p, p-bar -> 4
        }

    def compute_kinematics(momX, momY, momZ):
        pT = np.sqrt(momX**2 + momY**2)
        p = np.sqrt(momX**2 + momY**2 + momZ**2)
        cos = np.where(p > 0, momZ / p, 0)
        phi = np.arctan2(momY, momX)
        return p, pT, cos, phi

    def create_helix(posX, posY, posZ, momX, momY, momZ, charge):
        return p3.helix_obj(
            position=(float(posX), float(posY), float(posZ)),
            momentum=(float(momX), float(momY), float(momZ)),
            pivot=(float(posX), float(posY), float(posZ)),
            charge=int(charge),
        ).change_pivot(0,0,0)
    

    def get_mc_dict(evt: any, min_hits: int = 7, particle_id=[211], get_info: bool = False):
        mdcDigiCol = evt["TDigiEvent/m_mdcDigiCol"].array()
        trackIndex = mdcDigiCol.m_trackIndex
        mcParticle = evt["TMcEvent/m_mcParticleCol"].array()
        
        mc_fields = ["m_xInitialMomentum", "m_yInitialMomentum", "m_zInitialMomentum",
                    "m_xInitialPosition", "m_yInitialPosition", "m_zInitialPosition",
                    "m_particleID"]

        result_list = []
        # event = evt["TEvtHeader/m_eventId"].array()
        # run = evt["TEvtHeader/m_runId"].array()
        # print(len(trackIndex))
        for evt_idx in range(len(trackIndex)):
            # print(f"Processing Index: {evt_idx} ... run:{run[evt_idx]},event:{event[evt_idx]}")
            evt_trackIndex = trackIndex[evt_idx]
            evt_mc = mcParticle[evt_idx]

            if len(evt_mc) == 0 or len(evt_trackIndex) == 0:
                result_list.append({})
                continue

            idx_array = np.array(evt_trackIndex)
            # print("idx_array:", idx_array)
            idx_array = idx_array[(idx_array >= 0)]
            # print("filtered idx_array:", idx_array)
            idx_array = np.where(idx_array >= 1000, idx_array - 1000, idx_array)
            # print("adjusted idx_array:", idx_array)
            
            pid = evt_mc.m_particleID.to_numpy()
            # print("pid:", pid)
            valid_mask = np.isin(pid[idx_array], list(Match.VALID_PIDS))
            # print("valid_mask:", valid_mask)
            valid_indices = idx_array[valid_mask]
            # print("valid_indices:", valid_indices)
            
            if len(valid_indices) == 0:
                result_list.append({})
                continue
            
            unique_indices, counts = np.unique(valid_indices, return_counts=True)
            # print(f"unique_indices vs hits: {unique_indices} vs {counts}")
            mask = counts >= min_hits
            filtered_indices = unique_indices[mask]
            filtered_counts = counts[mask]
            pids = pid[filtered_indices].astype(int)
            
            if particle_id:
                # pdgid_mask = PDGID[0]
                pdgid_mask = np.isin(pids, particle_id)
                filtered_indices = filtered_indices[pdgid_mask]
                filtered_counts = filtered_counts[pdgid_mask]
                pids = pids[pdgid_mask]

            
            if len(pids) == 0:
                result_list.append({})
                continue

            
            base_result = {
                int(idx): {"nHits": int(count), "pid": int(pid_val)}
                for idx, count, pid_val in zip(filtered_indices, filtered_counts, pids)
            }
            # print("base_result:", base_result)
            # print("enhanced_result:", enhanced_result)
            if not get_info:
                result_list.append(base_result)
                continue
            
            try:
                mc_data = {field: getattr(evt_mc, field).to_numpy()[filtered_indices] for field in mc_fields}
                # print("mc_data:", mc_data)
            except IndexError:
                # print(f"MC data index out of bounds.")
                result_list.append(base_result)
                continue
            
            m_p, m_pT, m_cos, m_phi = Match.compute_kinematics(
                mc_data["m_xInitialMomentum"],
                mc_data["m_yInitialMomentum"],
                mc_data["m_zInitialMomentum"]
            )
            
            m_charge = [int(PDGID(pid_val).charge) for pid_val in pids]
            radius = np.sqrt(mc_data["m_xInitialPosition"]**2 + mc_data["m_yInitialPosition"]**2) 
            posX, posY, posZ = mc_data["m_xInitialPosition"], mc_data["m_yInitialPosition"], mc_data["m_zInitialPosition"]
            momX, momY, momZ = mc_data["m_xInitialMomentum"], mc_data["m_yInitialMomentum"], mc_data["m_zInitialMomentum"]
            
            enhanced_result = {}
            for i in range(len(filtered_indices)):
                helix = Match.create_helix(
                    posX[i], posY[i], posZ[i],
                    momX[i], momY[i], momZ[i],
                    m_charge[i]
                )

                idx = filtered_indices[i]
                # print(f"Processing idx: {idx} ")
                enhanced_result[int(idx)] = {
                    "nHits": base_result[int(idx)]["nHits"],
                    "pid": base_result[int(idx)]["pid"],
                    "Mc": {
                        # "pid": int(pids[i]),
                        "px": float(momX[i]),
                        "py": float(momY[i]),
                        "pz": float(momZ[i]),
                        "p": float(m_p[i]),
                        "pT": float(m_pT[i]),
                        "cos": float(m_cos[i]),
                        "phi": float(m_phi[i]),
                        "radius": float(radius[i]),
                        "charge": int(m_charge[i]),
                        "dr": helix.dr,
                        "phi0": helix.phi0,
                        "kappa": helix.kappa,
                        "dz": helix.dz,
                        "tanl": helix.tanl
                    }
                }
            # print("enhanced_result:", enhanced_result)
            result_list.append(enhanced_result)

        return result_list

    def get_rec_dict(evt):
        mdcDigiCol = evt["TDigiEvent/m_mdcDigiCol"].array()
        trackIndex = mdcDigiCol.m_trackIndex
        mdc_digi = p3.parse_mdc_digi(mdcDigiCol)
        mcParticle = evt["TMcEvent/m_mcParticleCol"].array()
        
        
        trackIndexOfDigiDict = [] # gid: trackIndex
        for i, (evt_gids, evt_idx, mc) in enumerate(zip(mdc_digi['gid'], trackIndex, mcParticle)):
            if i>=1:
                break
            print(f"Processing Index: {i} ...")
            idx_array = np.array(evt_idx)
            print("Original idx_array:", idx_array)
            idx_array = np.where(idx_array < 0, -1, idx_array)
            # print("Filtered idx_array (set <0 to -1):", idx_array)
            # idx_array = np.where(idx_array >= 10000, idx_array - 10000, idx_array)
            # print("idx_array:", idx_array)
            
            mask_keep_minus1 = (idx_array == -1)  # idx=-1 的掩码
            mask_valid_idx = (idx_array >= 0)      # idx>=0 的掩码（需进一步判断PID）
            print("mask_keep_minus1:", mask_keep_minus1)
            print("mask_valid_idx:", mask_valid_idx)
            
            pid = mc.m_particleID.to_numpy()
            print("pid:", pid)
            mask_valid_pid = np.isin(pid[idx_array[mask_valid_idx]], list(Match.VALID_PIDS))
            
            total_mask = np.zeros_like(idx_array, dtype=bool)
            total_mask[mask_keep_minus1] = True  # 保留 idx=-1
            total_mask[mask_valid_idx] = mask_valid_pid  # 对 idx>=0 应用PID掩码
            # print("total_mask:", total_mask)
            
            valid_gids = np.array(evt_gids, dtype=int)[total_mask]
            valid_indices = idx_array[total_mask]

            # gid:index
            event_dict = dict(zip(valid_gids, valid_indices))
            # print("event_dict:", event_dict)
            trackIndexOfDigiDict.append(event_dict)
        
        recMdcHitCol = evt["TRecEvent/m_recMdcHitCol"].array()
        mdcId = recMdcHitCol.m_mdcid
        mdc_digi = p3.parse_mdc_digi_id(mdcId)
        hit_trkId = recMdcHitCol.m_trkid  # recTrkId
        
        digiXtrk = [] #{trkid: [gid1, gid2, ...]}
        for evt_gids, evt_hit_trkId in zip(mdc_digi['gid'], hit_trkId):
            event_dict = defaultdict(list)
            # 用zip批量添加，避免逐个判断
            for gid, trkid in zip(evt_gids, evt_hit_trkId):
                event_dict[int(trkid)].append(int(gid))
            # print("event_dict:", event_dict)
            digiXtrk.append(event_dict)
        
        recMdcTrackCol = evt["TRecEvent/m_recMdcTrackCol"].array()
        trackId = recMdcTrackCol.m_trackId

        rec_dict = []
        for evt_idx, (evt_gids, evt_trackId, current_gid_map) in enumerate(zip(digiXtrk, trackId, trackIndexOfDigiDict)):
            # print(f"Processing Index: {evt_idx} ...")
            # print("mc_dict:", nHitOnMcParticle[])
            # print("evt_gids:", evt_gids)
            event_dict = {}
            if len(evt_trackId)==0:
                rec_dict.append(event_dict)
                continue
            
            # mc_valid_indices = set(nHitOnMcParticle[evt_idx].keys()) if nHitOnMcParticle[evt_idx] else set()
            # print("mc_valid_indices:", mc_valid_indices)
            track_ids = [int(trkid) for trkid in evt_trackId]
            for trkid_int in track_ids:
                gids = evt_gids.get(trkid_int, [])

                rec_counts = defaultdict(int)
                for gid_int in gids:
                    if gid_int in current_gid_map:
                        track_index = current_gid_map[gid_int]
                        rec_counts[track_index] += 1
                
                event_dict[trkid_int] = {
                    "Rec": {int(idx): {"nHits": cnt} for idx, cnt in rec_counts.items()}
                }
            # print("event_dict:", event_dict)
            rec_dict.append(event_dict)
        
        return rec_dict
    
    def get_recTrkMatchedWithMdcInfo(evt, rec_dict):
        # recTrackWithMc = Match.get_nHitOnRecMdcTrackWithMcParticleId(evt)
        recMdcTrackCol = evt["TRecEvent/m_recMdcTrackCol"].array()
        
        for i, (evt_recTrk_dict, evt_mdc_dict) in enumerate(zip(rec_dict, recMdcTrackCol)):

            if not evt_recTrk_dict:
                print(f"MdcInfo->Event {i} : no matched tracks found.")
                continue
            
            evt_helix = evt_mdc_dict.m_helix  # 假设为数组，shape=(N, 5)
            kinematics = p3.parse_helix(evt_helix)  # 假设返回含数组的对象
            
            px = kinematics.px  # 假设为NumPy数组，shape=(N,)
            py = kinematics.py
            pz = kinematics.pz
            x = kinematics.x 
            y = kinematics.y
            radius = np.sqrt(x ** 2 + y ** 2)
            charge = kinematics.charge
            helix_dr = evt_helix[:, 0]  # 批量提取dr列
            helix_phi0 = evt_helix[:, 1]
            helix_kappa = evt_helix[:, 2]
            helix_dz = evt_helix[:, 3]
            helix_tanl = evt_helix[:, 4]
            
            p, pT, cos, phi = Match.compute_kinematics(px, py, pz)
            track_items = evt_recTrk_dict.items()
            for trkid, track_info in track_items:
                trkid_int = int(trkid)  # 确保索引为整数
                
                track_info["Mdc"] = {
                    "px": float(px[trkid_int]),
                    "py": float(py[trkid_int]),
                    "pz": float(pz[trkid_int]),
                    "pT": float(pT[trkid_int]),
                    "p": float(p[trkid_int]),
                    "cos": float(cos[trkid_int]),
                    "phi": float(phi[trkid_int]),
                    "radius": float(radius[trkid_int]),
                    "charge": int(charge[trkid_int]),
                    "dr": float(helix_dr[trkid_int]),
                    "phi0": float(helix_phi0[trkid_int]),
                    "kappa": float(helix_kappa[trkid_int]),
                    "dz": float(helix_dz[trkid_int]),
                    "tanl": float(helix_tanl[trkid_int]),
                }
        
        return rec_dict

    def get_recTrkMatchedWithKalInfo(evt, rec_dict, mc_info_dict):
        # recTrackWithMc = Match.get_nHitOnRecMdcTrackWithMcParticleId(evt)
        # nHitOnMcParticle_with_MC = Match.get_nHitOnMcParticle(evt, get_info=True)
        recMdcKalTrackCol = evt["TRecEvent/m_recMdcKalTrackCol"].array()
        # event = evt["TEvtHeader/m_eventId"].array()
        # run = evt["TEvtHeader/m_runId"].array()
        count=0
        for i, (evt_recTrk_dict, evt_kal_dict, evt_mc_dict) in enumerate(zip(
            rec_dict, recMdcKalTrackCol, mc_info_dict
        )):
            # print(f"Processing Index{i} ... run:{run[i]},event:{event[i]}")
            if not evt_recTrk_dict:
                print("KalInfo->No reced tracks found in this event.")
                continue

            evt_stat = evt_kal_dict.m_stat
            evt_helix = evt_kal_dict.m_zhelix_e
            evt_trkid = evt_kal_dict.m_trackId

            kinematics = p3.parse_helix(evt_helix)
            
            charge = kinematics.charge
            px = kinematics.px
            py = kinematics.py
            pz = kinematics.pz
            p, pT, _, _ = Match.compute_kinematics(px, py, pz)
            
            track_items = evt_recTrk_dict.items()
            trkid_to_index = {trk: idx for idx, trk in enumerate(evt_trkid)}
            
            for trkid, track_info in track_items:
                index = trkid_to_index[trkid]
                status = 1
                if evt_mc_dict:
                    first_mc = next(iter(evt_mc_dict.values()))
                    pid = first_mc["pid"]
                    pid_mapping_loc = Match.PID_TO_INDEX_MAPPING.get(pid, 2)
                    status = int(evt_stat[index][0][pid_mapping_loc])
                else:
                    count+=1
                    print("No MC data found for this event.")
                    if 0 in evt_stat[index][0]:
                        status = 0

                track_info["Kal"] = {
                    "status": status, 
                    "px": float(px[index]),
                    "py": float(py[index]),
                    "pz": float(pz[index]),
                    "pT": float(pT[index]),
                    "p": float(p[index]),
                    "charge": int(charge[index]),
                    "dr": float(evt_helix[index][0]),
                    "phi0": float(evt_helix[index][1]),
                    "kappa": float(evt_helix[index][2]),
                    "dz": float(evt_helix[index][3]),
                    "tanl": float(evt_helix[index][4]),
                }
        print("No MC data found for total events:", count)
        return rec_dict
    
    def get_nTotRecHits(evt: any) -> List[Dict[int, int]]:
        recMdcTrackCol = evt["TRecEvent/m_recMdcTrackCol"].array()
        trackId = recMdcTrackCol.m_trackId
        nRecHits = recMdcTrackCol.m_nhits
        # event = evt["TEvtHeader/m_eventId"].array()
        # run = evt["TEvtHeader/m_runId"].array()
        
        nTotRecHits = []
        for i, (evt_trackId, evt_nRecHits) in enumerate(zip(trackId, nRecHits)):
            # current_event = event[i]  # 当前事例号
            # current_run = run[i]   
            event_dict = {}
            if len(evt_trackId) == 0 or len(evt_nRecHits) == 0:
                print("No reced tracks found in this event.")
                # print(f"index: {i} -- run: {current_run}, event: {current_event}")
                nTotRecHits.append(event_dict)
                continue

            trk_ids = np.array(evt_trackId)
            hits = np.array(evt_nRecHits)

            for trk_id, hit in zip(trk_ids, hits):
                event_dict[int(trk_id)] = int(hit)
            
            nTotRecHits.append(event_dict)
        
        return nTotRecHits




    def get_nHitsOntrack(nHitResult):

        # nHitResult = Match.get_nHitOnRecMdcTrackWithMcParticleId(evt)
        total_hits_list = []
        
        # 遍历每个事例
        for event_idx, event_data in enumerate(nHitResult):
            event_total_hits = {}  # 存储当前事例中每条径迹的总hits
            if not event_data:
                total_hits_list.append(event_total_hits)
                continue
            # 遍历事例中的每条径迹（trkid）
            for trkid, track_data in event_data.items():
                # 提取该径迹下的所有trackIndex对应的nHits
                rec_dict = track_data.get("Rec", {})  # 结构：{trackIndex: {'nHits': ...}, ...}
                total_hits = 0  # 累加当前trkid的所有hits
                
                # 遍历所有trackIndex，累加nHits
                for track_index, hit_info in rec_dict.items():
                    total_hits += hit_info.get("nHits", 0)  # 累加每个trackIndex的hits
                
                # 存储当前trkid的总hits
                event_total_hits[trkid] = total_hits
            
            # 将当前事例的结果添加到列表
            total_hits_list.append(event_total_hits)
        
        return total_hits_list

    def get_nHitOnRecMdcTrackWithMcParticleId_origin(evt: any):
        
        # 1. Get the mdcDigiCol and trackIndex
        mdcDigiCol = evt["TDigiEvent/m_mdcDigiCol"].array()
        trackIndex = mdcDigiCol.m_trackIndex
        mdc_digi = p3.parse_mdc_digi(mdcDigiCol)

        mcParticle = evt["TMcEvent/m_mcParticleCol"].array()
        VALID_PIDS = {11, -11, 13, -13, 211, -211, 321, -321, 2212, -2212}
        
        trackIndexOfDigiDict = []
        for i, (evt_gids, evt_idx) in enumerate(zip(mdc_digi['gid'], trackIndex)):
            pid = mcParticle[i].m_particleID.to_numpy()
            event_dict = {}
            for gid, idx in zip(evt_gids, evt_idx):
                if idx < 0:
                    idx = -1
                if idx >= 1000:
                    idx -= 1000
                if idx>=0 and pid[idx] not in VALID_PIDS:
                    continue
                if gid not in event_dict:
                    event_dict[int(gid)] = int(idx)
            trackIndexOfDigiDict.append(event_dict)
            
        
        # 2. Get the recMdcTrackCol and recMdcHitCol
        recMdcTrackCol = evt["TRecEvent/m_recMdcTrackCol"].array()
        trackId = recMdcTrackCol.m_trackId
        
        recMdcHitCol = evt["TRecEvent/m_recMdcHitCol"].array()
        mdcId = recMdcHitCol.m_mdcid
        mdc_digi = p3.parse_mdc_digi_id(mdcId)
        hit_trkId = recMdcHitCol.m_trkid #recTrkId
        # print("hit_trkId:",hit_trkId)
        
        # trkId:gid
        digiXtrk = []
        for evt_gids, evt_hit_trkId in zip(mdc_digi['gid'], hit_trkId):
            event_dict = defaultdict(list)
            for gid, trkid in zip(evt_gids, evt_hit_trkId):
                event_dict[int(trkid)].append(int(gid))
            digiXtrk.append(event_dict)
        # print("digiXtrk:",digiXtrk)
            
        nHitOnRecMdcTrackWithMcParticleId = []
        for evt_idx, (evt_gids, evt_trackId) in enumerate(zip(digiXtrk, trackId)):
            
            current_gid_trackId_map = trackIndexOfDigiDict[evt_idx]
            event_dict = {}
            for trkid in evt_trackId:
                trkid_int = int(trkid)
                track_dict = {"Rec": {}}
                for gid in evt_gids.get(trkid_int, []):  # 使用 get 避免键不存在的错误
                    gid_int = int(gid)
                    
                    if gid_int in current_gid_trackId_map:
                        track_index = current_gid_trackId_map[gid_int]
                        if track_index in track_dict["Rec"]:
                            track_dict["Rec"][track_index]["nHits"] += 1
                        else:
                            track_dict["Rec"][track_index] = {"nHits": 1}
                if track_dict["Rec"]:
                    event_dict[trkid_int] = track_dict

            nHitOnRecMdcTrackWithMcParticleId.append(event_dict)

        return nHitOnRecMdcTrackWithMcParticleId





if __name__ == "__main__":
    import time
    start_time = time.time()
    # filename = "/sharefs/bes/lyqian1220/fit/double_test/results_0603/run1/double_500.rec"
    # filename = "/sharefs/bes/lyqian1220/fit/four_test/four_trad_1k.rec"
    # filename = "/sharefs/bes/lyqian1220/fitting/results_0721/kalman/genfit_ml_e-_new.rec"
    filename = "/sharefs/bes/lyqian1220/fitting/results_ACAT/p211_1/genfit_trad_pi+.rec"
    # filename = "/sharefs/bes/lyqian1220/fitting/results_ACAT/mdc_trad_pi+.rec"
    f = p3.open(filename)
    evt = f["Event"]

    # list = Match.get_nRecTracks(evt)

    # nhitOnMcParticle = Match.get_nHitOnMcParticle(evt, min_hits=7, get_info=False)
    # print("nhitOnMcParticle:", len(nhitOnMcParticle))

    nhitOnMcParticle_MC = Match.get_nHitOnMcParticle(evt, PDGID=211, min_hits=7, get_info=True)
    print("nhitOnMcParticle_MC:", nhitOnMcParticle_MC[900])

    # nHitOnRecMdcTrackWithMcParticleId = Match.get_nHitOnRecMdcTrackWithMcParticleId_origin(evt)
    # print(nHitOnRecMdcTrackWithMcParticleId[1212])

    # get_nHitsOntrack = Match.get_nHitsOntrack(evt)
    # print(get_nHitsOntrack[6465])
    # nTotalRecHits = Match.get_nTotRecHits(evt)

    # print("nTotalRecHits:",nTotalRecHits)

    # recTrackWithMdc = Match.get_recTrkMatchedWithMdcInfo(evt)
    # print("recTrackWithMdc:", recTrackWithMdc)

    # recTrackWithKal = Match.get_recTrkMatchedWithKalInfo(evt)
    # print("recTrackWithKal:", recTrackWithKal[0])

    # nTotRecHits = Match.get_nTotRecHits(evt, min_hits=7)
    # print(nTotRecHits[6465])
    end_time = time.time()
    print(f"运行时间：{end_time - start_time:.4f} 秒")