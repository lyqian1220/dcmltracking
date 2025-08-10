import pybes3 as p3
from typing import List, Dict, Union
from collections import defaultdict
import math
import numpy as np
import awkward as ak
from particle import PDGID

class Match:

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
    
    def get_all_nHitOnMcParticle(evt: any, min_hits: int = 7) -> List[Dict[int, Dict[str, float]]]:
        mdcDigiCol = evt["TDigiEvent/m_mdcDigiCol"].array()
        trackIndex = mdcDigiCol.m_trackIndex
        mcParticle = evt["TMcEvent/m_mcParticleCol"].array()
        
        nHitOnMcParticle = []
        for evt_idx, (evt_trackIndex, mc) in enumerate(zip(trackIndex, mcParticle)):
            if len(mc) == 0 or len(evt_trackIndex) == 0:
                nHitOnMcParticle.append({})
                continue
                
            pid = mc.m_particleID.to_numpy()
            particle_counter = {}

            valid_indices = []
            for idx in evt_trackIndex:
                if idx < 0:  
                    continue
                if idx >= 1000:
                    idx -= 1000
                idx = int(idx)
                # if pid[idx] not in [11, -11, 13, -13, 211, -211, 321, -321, 2212, -2212]:
                #     continue
                #     print(f"Event {evt_idx}: Invalid PID {pid[idx]} at index {idx}")
                valid_indices.append(idx)
        
            # Count occurrences of valid indices using np.unique
            unique_indices, counts = np.unique(valid_indices, return_counts=True)
            for idx, nHits in zip(unique_indices, counts):
                particle_counter[int(idx)] = {
                    "nHits": int(nHits),
                    "pid": int(pid[idx])
                }
            
            
            # Filter out indices with nHits < min_hits
            filtered_counter = {
                idx: data for idx, data in particle_counter.items() if data["nHits"] >= min_hits
            }

            nHitOnMcParticle.append(filtered_counter)
        
        return nHitOnMcParticle

    def get_nHitOnMcParticle(evt: any, min_hits: int = 7) -> List[Dict[int, Dict[str, float]]]:
        mdcDigiCol = evt["TDigiEvent/m_mdcDigiCol"].array()
        trackIndex = mdcDigiCol.m_trackIndex
        mcParticle = evt["TMcEvent/m_mcParticleCol"].array()
        
        nHitOnMcParticle = []
        for evt_idx, (evt_trackIndex, mc) in enumerate(zip(trackIndex, mcParticle)):
            if len(mc) == 0 or len(evt_trackIndex) == 0:
                nHitOnMcParticle.append({})
                continue
                
            pid = mc.m_particleID.to_numpy()
            particle_counter = {}

            valid_indices = []
            for idx in evt_trackIndex:
                if idx < 0:  
                    continue
                if idx >= 1000:
                    idx -= 1000
                idx = int(idx)
                if pid[idx] not in [11, -11, 13, -13, 211, -211, 321, -321, 2212, -2212]:
                    continue
                #     print(f"Event {evt_idx}: Invalid PID {pid[idx]} at index {idx}")
                valid_indices.append(idx)
        
            # Count occurrences of valid indices using np.unique
            unique_indices, counts = np.unique(valid_indices, return_counts=True)
            for idx, nHits in zip(unique_indices, counts):
                particle_counter[int(idx)] = {
                    "nHits": int(nHits),
                    "pid": int(pid[idx])
                }
            
            
            # Filter out indices with nHits < min_hits
            filtered_counter = {
                idx: data for idx, data in particle_counter.items() if data["nHits"] >= min_hits
            }

            nHitOnMcParticle.append(filtered_counter)
        
        return nHitOnMcParticle

    def get_nHitOnMcParticle_with_MC(evt: any, min_hits: int = 7) -> List[Dict[int, Dict[str, float]]]:
        # Get hit counts from get_nHitOnMcParticle
        nHitOnMcParticle = Match.get_nHitOnMcParticle(evt, min_hits)
        mcParticle = evt["TMcEvent/m_mcParticleCol"].array()
        
        enhanced_nHitOnMcParticle = []
        for evt_idx, (filtered_counter, mc) in enumerate(zip(nHitOnMcParticle, mcParticle)):
            # print(f"Event {evt_idx}: ")
            if len(mc) == 0 or not filtered_counter:
                enhanced_nHitOnMcParticle.append({})
                continue

            # Get valid indices from filtered_counter
            valid_indices = np.array(list(filtered_counter.keys()), dtype=int)
            
            # Filter MC data for valid indices upfront
            try:
                mc_data = {
                    "momX": mc.m_xInitialMomentum.to_numpy()[valid_indices],
                    "momY": mc.m_yInitialMomentum.to_numpy()[valid_indices],
                    "momZ": mc.m_zInitialMomentum.to_numpy()[valid_indices],
                    "posX": mc.m_xInitialPosition.to_numpy()[valid_indices],
                    "posY": mc.m_yInitialPosition.to_numpy()[valid_indices],
                    "posZ": mc.m_zInitialPosition.to_numpy()[valid_indices],
                    "pid": mc.m_particleID.to_numpy()[valid_indices]
                }
            except IndexError:
                print(f"Event {evt_idx}: Index out of bounds for MC data")
                enhanced_nHitOnMcParticle.append({})
                continue

            # print("    evt_pid:", mc_data["pid"])
            m_p, m_pT, m_cos, m_phi = Match.compute_kinematics(mc_data["momX"], mc_data["momY"], mc_data["momZ"])
            m_charge = [int(PDGID(pid).charge) for pid in mc_data["pid"]]
            # print(f"   Charges: {m_charge}")
            
            # Build enhanced counter
            enhanced_counter = {}
            for i, idx in enumerate(valid_indices):
                helix = Match.create_helix(
                    mc_data["posX"][i], mc_data["posY"][i], mc_data["posZ"][i],
                    mc_data["momX"][i], mc_data["momY"][i], mc_data["momZ"][i],
                    m_charge[i]
                )
                
                enhanced_counter[int(idx)] = {
                    "nHits": filtered_counter[idx]["nHits"],
                    "Mc": {
                        "pid": int(mc_data["pid"][i]),
                        "px": float(mc_data["momX"][i]),
                        "py": float(mc_data["momY"][i]),
                        "pz": float(mc_data["momZ"][i]),
                        "p": float(m_p[i]),
                        "pT": float(m_pT[i]),
                        "cos": float(m_cos[i]),
                        "phi": float(m_phi[i]),
                        "charge": int(m_charge[i]),
                        "dr": helix.dr,
                        "phi0": helix.phi0,
                        "kappa": helix.kappa,
                        "dz": helix.dz,
                        "tanl": helix.tanl
                    }
                }

            enhanced_nHitOnMcParticle.append(enhanced_counter)

        return enhanced_nHitOnMcParticle
    
    def get_nHitOnRecMdcTrackWithMcParticleId(evt: any):
        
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
    
    def get_recTrkMatchedWithMdcInfo(evt:any):
        recTrackWithMc = Match.get_nHitOnRecMdcTrackWithMcParticleId(evt)
        recMdcTrackCol = evt["TRecEvent/m_recMdcTrackCol"].array()

        for i, (evt_recTrk_dict, evt_mdc_dict) in enumerate(zip(recTrackWithMc, recMdcTrackCol)):
            # print(f"\nProcessing Event: {i} ...")

            if not evt_recTrk_dict:
                print(f"Event {i} : no matched tracks found in this event.")
                continue

            evt_helix = evt_mdc_dict.m_helix
            kinematics = p3.parse_helix(evt_helix)
            evt_charge = kinematics.charge
            evt_px = kinematics.px
            evt_py = kinematics.py
            evt_pz = kinematics.pz
            evt_p, evt_pT, evt_cos, evt_phi = Match.compute_kinematics(evt_px, evt_py, evt_pz)

            for trkid, track_info in evt_recTrk_dict.items():
                
                track_info.update({
                    "Mdc": {
                        "px": float(evt_px[trkid]),
                        "py": float(evt_py[trkid]),
                        "pz": float(evt_pz[trkid]),
                        "pT": float(evt_pT[trkid]),
                        "p": float(evt_p[trkid]),
                        "cos": float(evt_cos[trkid]),
                        "phi": float(evt_phi[trkid]),
                        "charge": int(evt_charge[trkid]),
                        "dr": float(evt_helix[trkid][0]),
                        "phi0": float(evt_helix[trkid][1]),
                        "kappa": float(evt_helix[trkid][2]),
                        "dz": float(evt_helix[trkid][3]),
                        "tanl": float(evt_helix[trkid][4]),
                    }
                })
        
        return recTrackWithMc

    def get_recTrkMatchedWithKalInfo(evt:any):
        PID_TO_INDEX_MAPPING = {
            11: 0, -11: 0,  # e+, e- -> 0
            13: 1, -13: 1,  # μ+, μ- -> 1
            211: 2, -211: 2, # π+, π- -> 2
            321: 3, -321: 3, # K+, K- -> 3
            2212: 4, -2212: 4 # p, p-bar -> 4
        }

        recTrackWithMc = Match.get_nHitOnRecMdcTrackWithMcParticleId(evt)
        nHitOnMcParticle_with_MC = Match.get_nHitOnMcParticle_with_MC(evt)
        recMdcKalTrackCol = evt["TRecEvent/m_recMdcKalTrackCol"].array()

        for i, (evt_recTrk_dict, evt_kal_dict, evt_mc_dict) in enumerate(zip(recTrackWithMc, recMdcKalTrackCol, nHitOnMcParticle_with_MC)):
            # print(f"\nProcessing Event: {i} ...")
            # print("  evt_recTrk_dict:", evt_recTrk_dict)

            if not evt_recTrk_dict:
                # print("KalInfo->No matched tracks found in this event.")
                continue

            stat = evt_kal_dict.m_stat
            trackIndex = next(iter(evt_mc_dict.keys()))
            pid = evt_mc_dict[trackIndex]["Mc"]["pid"]
            pid_mapping_loc = PID_TO_INDEX_MAPPING.get(pid, 2)
            # print(f"   trackIndex: {trackIndex}, pid: {pid}")

            evt_helix = evt_kal_dict.m_zhelix_e
            evt_trkid = evt_kal_dict.m_trackId
            # print("  evt_trkid:", evt_trkid)

            kinematics = p3.parse_helix(evt_helix)
            evt_charge = kinematics.charge
            evt_px = kinematics.px
            evt_py = kinematics.py
            evt_pz = kinematics.pz
            evt_p, evt_pT, _, _ = Match.compute_kinematics(evt_px, evt_py, evt_pz)
            
            trkid_to_index = {trk: idx for idx, trk in enumerate(evt_trkid)}
            for trkid, track_info in evt_recTrk_dict.items():
                # print(f"  Processing Track ID: {trkid} ...")
                index = trkid_to_index[trkid]
                status = stat[index][0][pid_mapping_loc]
                # print("status:", status)

                track_info.update({
                    "Kal": {
                        "status": int(status),
                        "px": float(evt_px[index]),
                        "py": float(evt_py[index]),
                        "pz": float(evt_pz[index]),
                        "pT": float(evt_pT[index]),
                        "p": float(evt_p[index]),
                        "charge": int(evt_charge[index]),
                        "dr": float(evt_helix[index][0]),
                        "phi0": float(evt_helix[index][1]),
                        "kappa": float(evt_helix[index][2]),
                        "dz": float(evt_helix[index][3]),
                        "tanl": float(evt_helix[index][4]),
                    }
                })
        
        return recTrackWithMc








    def get_nTotRecHits(evt: any, min_hits: int = 7) -> List[Dict[int, int]]:
        """
        Get the total number of reconstructed hits in the event.
        
        Parameters:
            evt: Event data loaded from REC file
        
        Returns:
            out: A list of total hit counts for each event
            {"trackIndex": hit_count, ...}
        """
        recMdcTrackCol = evt["TRecEvent/m_recMdcTrackCol"].array()
        trackId = recMdcTrackCol.m_trackId
        nRecHits = recMdcTrackCol.m_nhits
        
        nTotRecHits = []
        for i, (evt_trackId, evt_nRecHits) in enumerate(zip(trackId, nRecHits)):
            event_dict = {}
            for trkid, nHits in zip(evt_trackId, evt_nRecHits):
                if nHits < min_hits:
                    continue
                event_dict[int(trkid)] = int(nHits)
            nTotRecHits.append(event_dict)
        return nTotRecHits



    def get_nEvents(evt: any) -> int:
        """
        Get the number of events in the REC file.
        
        Parameters:
            evt: Event data loaded from REC file
            
        Returns:
            out: Number of events in the REC file
        """
        nEvents = len(evt["TEvtHeader"].array())
        return nEvents

    def get_nRecTracks(evt: any) -> List[int]:
        """
        Get the number of reconstructed tracks in each event.
        
        Parameters:
            evt: Event data loaded from REC file
        
        Returns:
            out: List of number of reconstructed tracks for each event
        """
        recMdcTrackCol = evt["TRecEvent/m_recMdcTrackCol"].array()
        nRecTracks = []
        for recTrack in recMdcTrackCol:
            nRecTrack = 0
            trackId = recTrack.m_trackId
            print("trackId:",trackId)
            chi2 = recTrack.m_chi2
            nHits = recTrack.m_nhits
            ndof = recTrack.m_ndof
            # for trkid, chi2_val, nHits_val, ndof_val in zip(trackId, chi2, nHits, ndof):
            #     if trkid >= 1000:
            #         trkid -= 1000
            #     if trkid < 0 or chi2_val < 0 or nHits_val < 3 or ndof_val < 0:
            #         continue
            #     if chi2_val > 200:
            #         continue
            #     nRecTrack += 1
            for i in range(len(trackId)):
                # print("track: ",i)
                current_trkid = trackId[i][0] if isinstance(trackId[i], np.ndarray) else trackId[i]
                
                if current_trkid >= 1000:
                    current_trkid -= 1000
                if current_trkid < 0 or chi2[i] < 0 or nHits[i] < 3 or ndof[i] < 0:
                    continue
                if chi2[i] > 200:
                    continue
                    
                nRecTrack += 1
            nRecTracks.append(nRecTrack)
        return nRecTracks
    
    def get_nRecCorrectChargeTracks(evt: any) -> List[int]:
        """
        Get the number of reconstructed tracks in each event.
        
        Parameters:
            evt: Event data loaded from REC file
        
        Returns:
            out: List of number of reconstructed tracks for each event
        """
        recMdcTrackCol = evt["TRecEvent/m_recMdcTrackCol"].array()
        mcParticleCol = evt["TMcEvent/m_mcParticleCol"].array()
        
        nRecTracks = []
        for i, (recTrack, mcTrack) in enumerate(zip(recMdcTrackCol, mcParticleCol)):
            # print(f"\n=== Event: {i} ===")
            nRecTrack = 0

            mc_pid_numpy = ak.Array(mcTrack.m_particleID).to_numpy()
            mcCharge = Match.get_charge(mc_pid_numpy)

            helix = recTrack.m_helix
            phy_helix = p3.parse_helix(helix) 
            recCharge = phy_helix.charge
            # print("recQ:",recCharge)
            trackId = recTrack.m_trackId
            # print("trackId:",trackId)
            chi2 = recTrack.m_chi2
            nHits = recTrack.m_nhits
            ndof = recTrack.m_ndof
            for i in range(len(trackId)):
                # print("track: ",i)
                current_trkid = trackId[i][0] if isinstance(trackId[i], np.ndarray) else trackId[i]
                # print("current_trkid:",current_trkid)
                current_mcCharge = mcCharge[0] if isinstance(mcCharge, np.ndarray) else mcCharge
                # print("current_mcCharge:",current_mcCharge)
                if recCharge[i] != current_mcCharge:
                    continue
                
                if current_trkid >= 1000:
                    current_trkid -= 1000
                if current_trkid < 0 or chi2[i] < 0 or nHits[i] < 3 or ndof[i] < 0:
                    continue
                if chi2[i] > 200:
                    continue
                    
                nRecTrack += 1
            # print("nRecTrack:",nRecTrack)
            nRecTracks.append(nRecTrack)
        return nRecTracks
    
    def get_nRecWrongChargeTracks(evt: any) -> List[int]:
        """
        Get the number of reconstructed tracks in each event.
        
        Parameters:
            evt: Event data loaded from REC file
        
        Returns:
            out: List of number of reconstructed tracks for each event
        """
        recMdcTrackCol = evt["TRecEvent/m_recMdcTrackCol"].array()
        mcParticleCol = evt["TMcEvent/m_mcParticleCol"].array()
        
        nRecTracks = []
        for i, (recTrack, mcTrack) in enumerate(zip(recMdcTrackCol, mcParticleCol)):
            # print(f"\n=== Event: {i} ===")
            nRecTrack = 0

            mc_pid_numpy = ak.Array(mcTrack.m_particleID).to_numpy()
            mcCharge = Match.get_charge(mc_pid_numpy)

            helix = recTrack.m_helix
            phy_helix = p3.parse_helix(helix) 
            recCharge = phy_helix.charge
            # print("recQ:",recCharge)
            trackId = recTrack.m_trackId
            # print("trackId:",trackId)
            chi2 = recTrack.m_chi2
            nHits = recTrack.m_nhits
            ndof = recTrack.m_ndof
            for i in range(len(trackId)):
                # print("track: ",i)
                current_trkid = trackId[i][0] if isinstance(trackId[i], np.ndarray) else trackId[i]
                # print("current_trkid:",current_trkid)
                current_mcCharge = mcCharge[0] if isinstance(mcCharge, np.ndarray) else mcCharge
                # print("current_mcCharge:",current_mcCharge)
                if recCharge[i] == current_mcCharge:
                    continue
                
                if current_trkid >= 1000:
                    current_trkid -= 1000
                if current_trkid < 0 or chi2[i] < 0 or nHits[i] < 3 or ndof[i] < 0:
                    continue
                if chi2[i] > 200:
                    continue
                    
                nRecTrack += 1
            # print("nRecTrack:",nRecTrack)
            nRecTracks.append(nRecTrack)
        return nRecTracks

    def get_turnID(evt: any) -> List[Dict[int, int]]:
        
        ## TODO: need to validate the function
        
        """
        Calculate the turnID of hits based on track's radial momentum direction changes.
        
        Parameters:
            evt: Event data from REC file
        
        Returns:
            out: List of dictionaries mapping hit GID to turnID in each event
        """
        mdcMcHitCol = evt["TMcEvent/m_mdcMcHitCol"].array()
        trackIndex = mdcMcHitCol.m_trackIndex
        flightLength = mdcMcHitCol.m_flightLength
        gids = mdcMcHitCol.m_digiIdx
        posX = mdcMcHitCol.m_xPosition
        posY = mdcMcHitCol.m_yPosition
        momX = mdcMcHitCol.m_xMomentum
        momY = mdcMcHitCol.m_yMomentum

        # 1. Organize hits by track ID and sort by flight length
        mdcMcHitMap = []
        for evt_trk_ids, evt_gids, evt_flens, evt_px, evt_py, evt_mx, evt_my in zip(
            trackIndex, gids, flightLength, posX, posY, momX, momY
        ):
            track_hits = {}
            for trkid, gid, flen, px, py, mx, my in zip(
                evt_trk_ids, evt_gids, evt_flens, evt_px, evt_py, evt_mx, evt_my
            ):
                # Adjust track index
                trkid = int(trkid)
                if trkid >= 1000:
                    trkid -= 1000
                if trkid < 0:
                    continue
                
                # Store hit info with physical parameters
                hit_info = {
                    'gid': gid,
                    'fltLen': flen,
                    'posX': px,
                    'posY': py,
                    'momX': mx,
                    'momY': my
                }
                if trkid not in track_hits:
                    track_hits[trkid] = []
                track_hits[trkid].append(hit_info)
            
            # Sort hits by flight length for each track
            for trkid in track_hits:
                track_hits[trkid].sort(key=lambda x: x['fltLen'])
            
            mdcMcHitMap.append(track_hits)

        # 2. Calculate turnID based on momentum direction transitions
        turnID_results = []
        for event_hits in mdcMcHitMap:
            gid_turn_map = {}
            for trkid, hits in event_hits.items():
                turn_id = 1
                last_in_out = -999  # Initialize with invalid state
                
                for hit in hits:
                    # Calculate radial momentum component
                    px, py = hit['posX'], hit['posY']
                    mx, my = hit['momX'], hit['momY']
                    dot = px * mx + py * my
                    pos_mag = (px**2 + py**2)**0.5
                    mom_mag = (mx**2 + my**2)**0.5
                    
                    if pos_mag == 0 or mom_mag == 0:
                        mom_radial = 0.0
                    else:
                        mom_radial = dot / (pos_mag * mom_mag)
                    
                    # Determine in/out state
                    if mom_radial > 0.1:
                        in_out = 1
                    elif mom_radial < -0.1:
                        in_out = -1
                    else:
                        in_out = 0
                    
                    # Update turn ID on out->in transition
                    if last_in_out == -1 and in_out == 1:
                        turn_id += 1
                    
                    last_in_out = in_out
                    gid_turn_map[hit['gid']] = turn_id * in_out
            
            turnID_results.append(gid_turn_map)
        
        return turnID_results







if __name__ == "__main__":

    filename = "/sharefs/bes/lyqian1220/fit/double_test/results_0603/run1/double_500.rec"
    # filename = "/sharefs/bes/lyqian1220/fit/four_test/four_trad_1k.rec"
    f = p3.open(filename)
    evt = f["Event"]

    # list = Match.get_nRecTracks(evt)

    # nhitOnMcParticle = Match.get_nHitOnMcParticle(evt, min_hits=7)
    # print("nhitOnMcParticle:", nhitOnMcParticle)

    # nhitOnMcParticle_MC = Match.get_nHitOnMcParticle_with_MC(evt, min_hits=7)
    # print("nhitOnMcParticle_MC:", nhitOnMcParticle_MC[213])

    # nHitOnRecMdcTrackWithMcParticleId = Match.get_nHitOnRecMdcTrackWithMcParticleId(evt)
    


    # nTotalRecHits = Match.get_nTotRecHits(evt)
    # print("nTotalRecHits:",nTotalRecHits)

    recTrackWithMdc = Match.get_recTrkMatchedWithMdcInfo(evt)
    print("recTrackWithMdc:", recTrackWithMdc)

    # recTrackWithKal = Match.get_recTrkMatchedWithKalInfo(evt)
    # print("recTrackWithKal:", recTrackWithKal[0])