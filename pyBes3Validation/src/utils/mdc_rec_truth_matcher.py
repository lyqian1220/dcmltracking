import pybes3 as p3
from typing import List, Dict, Union
from collections import defaultdict
import numpy as np
import awkward as ak
from particle import PDGID
from src.utils.utils import get_particle_id_from_track_index
from collections import Counter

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


    def get_nHitOnMcParticle(evt: any, min_hits: int = 7) -> List[Dict[int, Dict[str, float]]]:
        mdcDigiCol = evt["TDigiEvent/m_mdcDigiCol"].array()
        mcParticle = evt["TMcEvent/m_mcParticleCol"].array()

        trackIndex = mdcDigiCol.m_trackIndex

        nHitOnMcParticle = []
        for evt_idx, (digi_trackIndex, mc) in enumerate(zip(trackIndex, mcParticle)):
            # Skip events wo McParticle or Digits
            if len(mc) == 0 or len(digi_trackIndex) == 0:
                nHitOnMcParticle.append({})
                continue

            # # TODO: Check if digi_trackIndex is a int pid_kept array
            # pid_kept = [ 11, -11, 13, -13, 22, 111, 211, -211, 321, -321, 2212, -2212]

            # Get particle ID from track index
            digi_trackIndex = [get_particle_id_from_track_index(x) for x in ak.to_list(digi_trackIndex)]

            particle_counts = Counter(ak.to_list(digi_trackIndex))

            # Filter out indices with nHits < min_hits
            filtered_counts = {k: v for k, v in particle_counts.items() if v >= min_hits}

            nHitOnMcParticle.append(filtered_counts)

        return nHitOnMcParticle

    def get_nHitOnMcParticle_with_MC(evt: any, min_hits: int = 7) -> List[Dict[int, Dict[str, float]]]:
        # Get hit counts from get_nHitOnMcParticle
        nHitOnMcParticle = Match.get_nHitOnMcParticle(evt, min_hits)
        print("nHitOnMcParticle:", nHitOnMcParticle)
        mcParticle = evt["TMcEvent/m_mcParticleCol"].array()

        enhanced_nHitOnMcParticle = []
        for evt_idx, (filtered_counter, mc) in enumerate(zip(nHitOnMcParticle, mcParticle)):
            print("filtered_counter:", filtered_counter)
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

            m_p, m_pT, m_cos, m_phi = Match.compute_kinematics(mc_data["momX"], mc_data["momY"], mc_data["momZ"])
            m_charge = [int(PDGID(pid).charge) for pid in mc_data["pid"]]

            # Build enhanced counter
            enhanced_counter = {}
            for i, idx in enumerate(valid_indices):
                if m_charge[i] not in [-1, 1]:
                    print(f"Event {evt_idx}: Invalid charge {m_charge[i]} for PID {mc_data['pid'][i]}")
                    continue

                helix = Match.create_helix(
                    mc_data["posX"][i], mc_data["posY"][i], mc_data["posZ"][i],
                    mc_data["momX"][i], mc_data["momY"][i], mc_data["momZ"][i],
                    m_charge[i]
                )

                enhanced_counter[int(idx)] = {
                    "nHits": filtered_counter[idx],
                    "pid": int(mc_data["pid"][i]),
                    "charge": int(m_charge[i]),
                    "kinematics": {
                        "px": float(mc_data["momX"][i]),
                        "py": float(mc_data["momY"][i]),
                        "pz": float(mc_data["momZ"][i]),
                        "p": float(m_p[i]),
                        "pT": float(m_pT[i]),
                        "cos": float(m_cos[i]),
                        "phi": float(m_phi[i]),
                    },
                    "helix": {
                        "dr": helix.dr,
                        "phi0": helix.phi0,
                        "kappa": helix.kappa,
                        "dz": helix.dz,
                        "tanl": helix.tanl,
                    }
                }

            enhanced_nHitOnMcParticle.append(enhanced_counter)

        return enhanced_nHitOnMcParticle

    def get_nHitOnRecMdcTrackWithMcParticleId(evt: any):

        # 1. Get the mdcDigiCol and trackIndex
        mdcDigiCol = evt["TDigiEvent/m_mdcDigiCol"].array()
        trackIndex = mdcDigiCol.m_trackIndex
        mdc_digi = p3.parse_mdc_digi(mdcDigiCol)

        trackIndexOfDigiDict = []
        for evt_gids, evt_idx in zip(mdc_digi['gid'], trackIndex):
            event_dict = {}
            for gid, idx in zip(evt_gids, evt_idx):
                if idx >= 1000:
                    idx -= 1000
                if idx < 0:
                    idx = -1 #The noise is uniformly set to -1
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

        # trkId:gid
        digiXtrk = []
        for evt_gids, evt_hit_trkId in zip(mdc_digi['gid'], hit_trkId):
            event_dict = defaultdict(list)
            for gid, trkid in zip(evt_gids, evt_hit_trkId):
                event_dict[int(trkid)].append(int(gid))
            digiXtrk.append(event_dict)

        nHitOnRecMdcTrackWithMcParticleId = []
        for evt_idx, (evt_gids, evt_trackId) in enumerate(zip(digiXtrk, trackId)):
            current_gid_trackId_map = trackIndexOfDigiDict[evt_idx]
            event_dict = defaultdict(lambda: defaultdict(int))
            for trkid in evt_trackId:
                for gid in evt_gids[trkid]:
                    gid_int = int(gid)
                    if gid_int in current_gid_trackId_map:
                        track_index = current_gid_trackId_map[gid_int]
                        event_dict[int(trkid)][track_index] += 1
            nHitOnRecMdcTrackWithMcParticleId.append(dict(event_dict))

        return nHitOnRecMdcTrackWithMcParticleId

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
        # return a tuple of trackId and nRecHits
        nTotRecHits = []
        for evt_trackId, evt_nRecHits in zip(trackId, nRecHits):
            event_dict = {}
            for trkid, nhit in zip(evt_trackId, evt_nRecHits):
                if nhit < min_hits:
                    continue
                event_dict[int(trkid)] = int(nhit)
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