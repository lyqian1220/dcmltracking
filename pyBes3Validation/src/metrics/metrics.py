import pybes3 as p3
from src.utils.mdc_rec_truth_matcher import Match
import math
from typing import List, Optional


def total_track_metrics(evt: any) -> List[dict]:
    """
    Calculate efficiency and purity for all tracks in all events without any filtering.

    Returns:
    - list: A list of dictionaries, one per event. Each event dictionary maps track IDs (`trkid`) to a list
            of track metrics. Each track metric is a dictionary with the MC trackIndex (`t_trackIndex`, integer)
            as the key and a nested dictionary containing:
                - "eff" (float): Efficiency (matched hits / truth hits, or -1 if no MC match).
                - "purity" (float): Purity (matched hits / total reconstructed hits).
            Example:
            [
                {0: [{0: {"eff": 0.84, "purity": 0.933}}, {1: {"eff": 0.5, "purity": 0.833}}], 1: [...]},
                {},  # Empty event if no reconstructed tracks
                ...
            ]
    """

    # a list of trackId : nRecHit
    num_TotalRecHits = Match.get_nTotRecHits(evt)
    print("type(num_TotalRecHits):", type(num_TotalRecHits))
    nHitOnMcParticle = Match.get_nHitOnMcParticle(evt)
    nHitOnRecMdcTrackWithMcParticleId = Match.get_nHitOnRecMdcTrackWithMcParticleId(evt)

    all_list = []
    for i in range(len(nHitOnMcParticle)):
        event_dict = {}

        if not nHitOnRecMdcTrackWithMcParticleId[i]:
            all_list.append(event_dict)
            print(f"*total_track_metrics -> Event {i} has no reconstructed tracks.")
            continue

        # loop over tracks
        # {0: defaultdict(<class 'int'>, {0: 42}), 1: defaultdict(<class 'int'>, {0: 10, -1: 2})}
        for trkid, rec_dict in nHitOnRecMdcTrackWithMcParticleId[i].items():
            if trkid not in num_TotalRecHits[i]:
                continue

            event_dict[trkid] = []
            nTotalRecHits = num_TotalRecHits[i][trkid]

            for t_trackIndex, nSharedHits in rec_dict.items():
                purity = round(nSharedHits / nTotalRecHits if nTotalRecHits > 0 else 0, 3)

                if t_trackIndex in nHitOnMcParticle[i] :
                    nTruthHits = nHitOnMcParticle[i][t_trackIndex]
                    eff = round(nSharedHits / nTruthHits if nTruthHits > 0 else 0, 3)

                else:
                    eff = -1

                trackIndex_dict = {
                    t_trackIndex: {
                        "eff": eff,
                        "purity": purity,
                    }
                }
                event_dict[trkid].append(trackIndex_dict)

        all_list.append(event_dict)

    return all_list

def fake_track_metrics(evt: any) -> [List[dict], List[dict]]:
    """
    Classify reconstructed tracks into matched and fake categories based on efficiency and purity.

    Returns:
        tuple: (matched_dict, fake_dict)
            - matched_dict: List of dictionaries per event, containing matched tracks.
            - fake_dict: List of dictionaries per event, containing fake tracks (all t_trackIndex == -1).
            Each dictionary has the same structure as total_track_metrics output:
            [
                {trkid: [{t_trackIndex: {"eff": float, "purity": float}}, ...], ...},
                {},  # Empty event
                ...
            ]
    """

    metrics = total_track_metrics(evt)

    matched_dict = []  # Matched tracks
    fake_dict = []     # Fake tracks (all t_trackIndex == -1 in a track)

    # Loop over events
    for i, evt_rec_dict in enumerate(metrics):
        # print(f"\nmetrics for event {i}: {evt_rec_dict}")
        evt_matched_dict = {}
        evt_fake_dict = {}

        if not evt_rec_dict:
            matched_dict.append(evt_matched_dict)
            fake_dict.append(evt_fake_dict)
            continue

        # Step 1: Process each trkid to identify fake tracks
        for trkid, track_list in evt_rec_dict.items():
            all_negative_one = all(
                next(iter(track)) == -1 for track in track_list
            )

            if all_negative_one:
                evt_fake_dict[trkid] = track_list
                # print(f"Track {trkid} is fake (all trackIndex == -1)")
            else:
                if len(track_list) == 1:
                    # print("len(track_list) == 1")
                    evt_matched_dict[trkid] = track_list
                    # print(f"Track {trkid} is matched with single track: {track_list[0]}")

                else:
                    # track hits are composed of multiple t_trackIndex
                    best_track = max(
                        track_list,
                        key=lambda x: (
                            x[next(iter(x))]["eff"],
                            x[next(iter(x))]["purity"]
                        )
                    )
                    evt_matched_dict[trkid] = [best_track]
                    # print(f"Track {trkid} best track: {best_track}")

        matched_dict.append(evt_matched_dict)
        fake_dict.append(evt_fake_dict)

    return matched_dict, fake_dict

def matched_and_clone_track_metrics(evt: any) -> [List[dict], List[dict]]:
    """
    Filter out clone tracks from matched_dict and create a clone_track_dict.
    Clone tracks are tracks with the same t_trackIndex across different trkids in an event.
    The best track for each t_trackIndex is kept in matched_dict, selected by highest purity, then eff.

    Parameters:
        matched_dict: List of dictionaries per event, containing matched tracks from sorted_track_metrics.
                      Format: [{trkid: [{t_trackIndex: {"eff": float, "purity": float}}, ...], ...}, ...]

    Returns:
        tuple: (updated_matched_dict, clone_track_dict)
            - updated_matched_dict: List of dictionaries with only the best track per t_trackIndex.
            - clone_track_dict: List of dictionaries with clone tracks (non-best tracks for each t_trackIndex).
            Each dictionary has the same structure as matched_dict.
    """

    matched_dict, _ = fake_track_metrics(evt)

    updated_matched_dict = []
    clone_track_dict = []

    for evt_index, evt_dict in enumerate(matched_dict):
        # print(f"\nProcessing event {evt_index}: {evt_dict}")
        evt_updated_matched_dict = {}
        evt_clone_track_dict = {}

        if not evt_dict:
            updated_matched_dict.append(evt_updated_matched_dict)
            clone_track_dict.append(evt_clone_track_dict)
            continue

        tracks_by_index = {}
        for trkid, track_list in evt_dict.items():
            for track in track_list:
                t_trackIndex = next(iter(track))
                metrics_data = track[t_trackIndex]
                eff = metrics_data["eff"]
                purity = metrics_data["purity"]

                if t_trackIndex not in tracks_by_index:
                    tracks_by_index[t_trackIndex] = []
                tracks_by_index[t_trackIndex].append({
                    "trackId": trkid,
                    "track": track,
                    "eff": eff,
                    "purity": purity,
                })

        # print(f"tracks_by_index: {tracks_by_index}")

        for t_trackIndex, track_candidates in tracks_by_index.items():
            if len(track_candidates) == 1:
                # print(f"Only one track candidate for t_trackIndex={t_trackIndex}, using it directly.")
                trkid = track_candidates[0]["trackId"]
                if trkid not in evt_updated_matched_dict:
                    evt_updated_matched_dict[trkid] = []
                evt_updated_matched_dict[trkid].append(track_candidates[0]["track"])
                # print(f"track_candidate is: {track_candidates[0]['track']}")
            else:
                # print(f"Multiple track candidates for t_trackIndex={t_trackIndex}!!!")
                best_candidate = max(
                    track_candidates,
                    key=lambda x: (x["eff"], x["purity"])
                )
                best_trkid = best_candidate["trackId"]

                if best_trkid not in evt_updated_matched_dict:
                    evt_updated_matched_dict[best_trkid] = []
                evt_updated_matched_dict[best_trkid].append(best_candidate["track"])

                for candidate in track_candidates:
                    if candidate["trackId"] != best_trkid:
                        trkid = candidate["trackId"]
                        if trkid not in evt_clone_track_dict:
                            evt_clone_track_dict[trkid] = []
                        evt_clone_track_dict[trkid].append(candidate["track"])

        # print("evt_updated_matched_dict:", evt_updated_matched_dict)
        # print("evt_clone_track_dict:", evt_clone_track_dict)
        updated_matched_dict.append(evt_updated_matched_dict)
        clone_track_dict.append(evt_clone_track_dict)

    return updated_matched_dict, clone_track_dict

def good_and_fake_track_metrics(evt: any) -> [List[dict], List[dict]]:
    """
    Filter tracks from updated_matched_dict into good and fake tracks based on efficiency and purity.
    A track is considered good if eff > 0.5 and purity > 0.60, otherwise it's fake.

    Parameters:
        updated_matched_dict: List of dictionaries containing matched tracks.
                             Format: [{trkid: [{t_trackIndex: {"eff": float, "purity": float}}, ...], ...}, ...]

    Returns:
        tuple: (good_track_dict, fake_track_dict)
            - good_track_dict: List of dictionaries with tracks meeting eff > 0.5 and purity > 0.60.
            - fake_track_dict: List of dictionaries with tracks not meeting the criteria.
            Each dictionary has the same structure as updated_matched_dict.
    """
    updated_matched_dict, _ = matched_and_clone_track_metrics(evt)
    good_track_dict = []
    fake_track_dict = []
    good_count = 0
    fake_count = 0
    for evt_dict in updated_matched_dict:
        evt_good_track_dict = {}
        evt_fake_track_dict = {}

        if not evt_dict:
            good_track_dict.append(evt_good_track_dict)
            fake_track_dict.append(evt_fake_track_dict)
            continue

        for trkid, track_list in evt_dict.items():
            for track in track_list:
                t_trackIndex = next(iter(track))
                metrics_data = track[t_trackIndex]
                eff = metrics_data["eff"]
                purity = metrics_data["purity"]

                if eff > 0.5 and purity > 0.60:
                    good_count+=1
                    if trkid not in evt_good_track_dict:
                        evt_good_track_dict[trkid] = []
                    evt_good_track_dict[trkid].append(track)
                else:
                    fake_count += 1
                    if trkid not in evt_fake_track_dict:
                        evt_fake_track_dict[trkid] = []
                    evt_fake_track_dict[trkid].append(track)

        good_track_dict.append(evt_good_track_dict)
        fake_track_dict.append(evt_fake_track_dict)

    return good_track_dict, fake_track_dict, good_count, fake_count


def good_charge_track_metrics_with_recMdc(evt: any) -> List[dict]:
    """
    Augments matched track metrics with kinematics and helix information, filtering by charge matching.

    Returns:
        List[Dict[int, Dict]]: List of event dictionaries, each mapping trackId to matched_info,
                               kinematics (px, py, pz, pT, p, charge), and helix (dr, phi0, kappa, dz, tanl).
    """
    good_matched_dict, _ = good_and_fake_track_metrics(evt)
    # trkid -> list of {t_trackIndex: {"eff": float, "purity": float}}
    mc_data = Match.get_nHitOnMcParticle_with_MC(evt, min_hits=7)
    recMdcTrack = evt["TRecEvent/m_recMdcTrackCol"].array()
    helix = recMdcTrack["m_helix"]

    matched_count = 0  # Counter for charge-matched tracks
    wrong_charge_count = 0
    good_matched_dict_with_rec_info = []
    for evt_index, (evt_good_matched_dict, evt_helix_dict, evt_mc_data) in enumerate(zip(good_matched_dict, helix, mc_data)):
        print(f"\nEvent {evt_index}: ")
        kinematics = p3.parse_helix(evt_helix_dict)
        px = kinematics.px
        py = kinematics.py
        pz = kinematics.pz
        charge = kinematics.charge
        m_p, m_pT, _, _ = Match.compute_kinematics(px, py, pz)

        evt_result = {}
        if not evt_good_matched_dict or not evt_mc_data:
            good_matched_dict_with_rec_info.append(evt_result)
            continue

        # Iterate through tracks in good_matched_dict
        for track_id, matched_info in evt_good_matched_dict.items():
            print(f"trackid {track_id}: {matched_info}")
            # matched_info is a list of track dictionaries
            for track in matched_info:
                # Get t_trackIndex from the track dictionary
                try:
                    t_trackIndex = next(iter(track))  # Get the t_trackIndex key
                    print("t_trackIndex:",t_trackIndex)
                except (StopIteration, TypeError):
                    continue  # Skip if track dictionary is empty or invalid

                # Check if t_trackIndex exists in mc_data and compare charges
                if t_trackIndex in evt_mc_data:
                    mc_charge = evt_mc_data[t_trackIndex]["charge"]
                    rec_charge = int(charge[track_id]) if track_id < len(charge) else None
                    print(f"mc_charge: {mc_charge} - rec_charge: {rec_charge}")

                    # Only include tracks where charges match
                    if mc_charge is not None and rec_charge is not None and mc_charge == rec_charge:
                        print("charge matched!!!")
                        matched_count += 1  # Increment counter
                        # Ensure track_id is within bounds of kinematics arrays
                        if track_id < len(px):
                            evt_result[track_id] = {
                                "matched_info": track,  # Store the single track dictionary
                                "kinematics": {
                                    "px": round(float(px[track_id]), 3),
                                    "py": round(float(py[track_id]), 3),
                                    "pz": round(float(pz[track_id]), 3),
                                    "pT": round(float(m_pT[track_id]), 3),
                                    "p": round(float(m_p[track_id]), 3),
                                    "charge": rec_charge
                                },
                                "helix": {
                                    "dr": round(float(evt_helix_dict[track_id][0]), 3),
                                    "phi0": round(float(evt_helix_dict[track_id][1]), 3),
                                    "kappa": round(float(evt_helix_dict[track_id][2]), 3),
                                    "dz": round(float(evt_helix_dict[track_id][3]), 3),
                                    "tanl": round(float(evt_helix_dict[track_id][4]), 3),
                                }
                            }
                    else:
                        print("wrong charge!!!")
                        wrong_charge_count += 1

        good_matched_dict_with_rec_info.append(evt_result)

    return good_matched_dict_with_rec_info, matched_count, wrong_charge_count


def good_charge_track_metrics_with_recKal_charge(evt: any) -> List[dict]:
    """
    Augments matched track metrics with kinematics and helix information, filtering by charge matching.

    Args:
        evt: Event data containing reconstructed tracks.
        good_matched_dict: List of dictionaries mapping trkid to list of {t_trackIndex: {"eff": float, "purity": float}}.
        mc_data: List of dictionaries mapping trackIndex to MC particle info including charge.

    Returns:
        List[Dict[int, Dict]]: List of event dictionaries, each mapping trackId to matched_info,
                               kinematics (px, py, pz, pT, p, charge), and helix (dr, phi0, kappa, dz, tanl).
    """
    PID_TO_INDEX_MAPPING = {
        11: 0, -11: 0,  # e+, e- -> 0
        13: 1, -13: 1,  # μ+, μ- -> 1
        211: 2, -211: 2, # π+, π- -> 2
        321: 3, -321: 3, # K+, K- -> 3
        2212: 4, -2212: 4 # p, p-bar -> 4
    }

    good_matched_dict, _ = good_and_fake_track_metrics(evt)
    mc_data = Match.get_nHitOnMcParticle_with_MC(evt, min_hits=7)
    recMdcKalTrack = evt["TRecEvent/m_recMdcKalTrackCol"].array()

    matched_kal_count = 0  # Counter for charge-matched tracks
    wrong_charge_track = 0
    good_matched_dict_with_kal_info = []
    for evt_index, (evt_good_matched_dict, evt_kal_dict, evt_mc_data) in enumerate(zip(good_matched_dict, recMdcKalTrack, mc_data)):
        print(f"Event {evt_index}:")
        stat = evt_kal_dict.m_stat
        helix = evt_kal_dict.m_zhelix_e

        kinematics = p3.parse_helix(helix)
        charge = kinematics.charge
        px = kinematics.px
        py = kinematics.py
        pz = kinematics.pz

        m_p, m_pT, _, _ = Match.compute_kinematics(px, py, pz)

        evt_result = {}
        if not evt_good_matched_dict or not evt_mc_data:
            good_matched_dict_with_kal_info.append(evt_result)
            continue

        # Iterate through tracks in good_matched_dict
        for track_id, matched_info in evt_good_matched_dict.items():
            print(f"trackId {track_id}: {matched_info}")
            for track in matched_info:
                try:
                    t_trackIndex = next(iter(track))  # Get the t_trackIndex key
                    print("t_trackIndex:",t_trackIndex)
                except (StopIteration, TypeError):
                    continue  # Skip if track dictionary is empty or invalid

                if t_trackIndex in evt_mc_data:
                    mc_charge = evt_mc_data[t_trackIndex]["charge"]
                    rec_charge = int(charge[track_id])
                    print(f"mc_charge: {mc_charge} - rec_charge: {rec_charge}")

                    if mc_charge is not None and rec_charge is not None and mc_charge == rec_charge:
                        print("matched!!!")
                        matched_kal_count += 1  # Increment counter

                        pid = evt_mc_data[t_trackIndex]["pid"]
                        pid_mapping_loc = PID_TO_INDEX_MAPPING.get(pid, 2)
                        status = stat[track_id][0][pid_mapping_loc] if track_id < len(stat) else 0

                        if track_id < len(px):
                            evt_result[track_id] = {
                                "matched_info": track,
                                "status": int(status),  # Fixed key name from "status:" to "status"
                                "kinematics": {
                                    "px": round(float(px[track_id]), 3),
                                    "py": round(float(py[track_id]), 3),
                                    "pz": round(float(pz[track_id]), 3),
                                    "pT": round(float(m_pT[track_id]), 3),
                                    "p": round(float(m_p[track_id]), 3),
                                    "charge": rec_charge
                                },
                                "helix": {
                                    "dr": round(float(helix[track_id][0]), 3),
                                    "phi0": round(float(helix[track_id][1]), 3),
                                    "kappa": round(float(helix[track_id][2]), 3),
                                    "dz": round(float(helix[track_id][3]), 3),
                                    "tanl": round(float(helix[track_id][4]), 3),
                                }
                            }
                    else:
                        print("wrong charge!!!")
                        wrong_charge_track += 1

        good_matched_dict_with_kal_info.append(evt_result)

    return good_matched_dict_with_kal_info

def good_charge_track_metrics_with_recKal(evt: any) -> List[dict]:
    """
    Augments matched track metrics with kinematics and helix information.

    Returns:
        List[Dict[int, Dict]]: List of event dictionaries, each mapping trackId to matched_info,
                               kinematics (px, py, pz, pT, p, charge), and helix (dr, phi0, kappa, dz, tanl).
    """
    PID_TO_INDEX_MAPPING = {
        11: 0, -11: 0,  # e+, e- -> 0
        13: 1, -13: 1,  # μ+, μ- -> 1
        211: 2, -211: 2, # π+, π- -> 2
        321: 3, -321: 3, # K+, K- -> 3
        2212: 4, -2212: 4 # p, p-bar -> 4
    }

    nHitOnMcParticle_with_MC = Match.get_nHitOnMcParticle_with_MC(evt)
    good_matched_dict, _ = good_and_fake_track_metrics(evt)   #trkid->trackIndex
    recMdcKalTrack = evt["TRecEvent/m_recMdcKalTrackCol"].array()

    good_matched_dict_with_kal_info = []
    for evt_index, (evt_good_matched_dict, evt_kal_dict) in enumerate(zip(good_matched_dict, recMdcKalTrack)):
        # print("evt ", evt_index)
        stat = evt_kal_dict.m_stat
        helix = evt_kal_dict.m_zhelix_e

        kinematics = p3.parse_helix(helix)
        charge = kinematics.charge
        px = kinematics.px
        py = kinematics.py
        pz = kinematics.pz

        m_p, m_pT, _, _ = Match.compute_kinematics(px, py, pz)

        evt_result = {}
        if not evt_good_matched_dict:
            good_matched_dict_with_kal_info.append(evt_result)
            continue

        # Iterate through tracks in good_matched_dict
        for track_id, matched_info in evt_good_matched_dict.items():
            # print(f"trk {track_id}: {matched_info}")
            track_index = list(matched_info[0].keys())[0]
            pid = nHitOnMcParticle_with_MC[evt_index][track_index]["pid"]
            pid_mapping_loc = PID_TO_INDEX_MAPPING.get(pid, 2)
            status = stat[track_id][0][pid_mapping_loc]
            # print(f"pid:{pid} - stat:{status} - type: {type(status)}")

            # Ensure track_id is within bounds of kinematics arrays
            if track_id < len(px):
                evt_result[track_id] = {
                    "matched_info": matched_info[0],
                    "status:": int(status),
                    "kinematics": {
                        "px": round(float(px[track_id]), 3),
                        "py": round(float(py[track_id]), 3),
                        "pz": round(float(pz[track_id]), 3),
                        "pT": round(float(m_pT[track_id]), 3),
                        "p": round(float(m_p[track_id]), 3),
                        "charge": int(charge[track_id])
                    },
                    "helix": {
                        "dr": round(float(helix[track_id][0]), 3),
                        "phi0": round(float(helix[track_id][1]), 3),
                        "kappa": round(float(helix[track_id][2]), 3),
                        "dz": round(float(helix[track_id][3]), 3),
                        "tanl": round(float(helix[track_id][4]), 3),
                    }  # Store helix information
                }
                # print(f"trackId: {track_id}: {evt_result[track_id]}")

        good_matched_dict_with_kal_info.append(evt_result)

    return good_matched_dict_with_kal_info


def hit_eff(evt: any) -> [List[Optional[List[float]]], List[float]]:
    """
    Calculate the hit efficiency for the track

    Return:
        hit efficiency: in %
        hit efficiency error: in %
    """
    nHitOnRecMdcTrackWithMcParticleId,digiXtrk,current_gid_trackId_map = Match.get_nHitOnRecMdcTrackWithMcParticleId(evt)
    nHitOnMcParticle = Match.get_nHitOnMcParticle(evt)


    # print("nHitOnMcParticle:",len(nHitOnMcParticle))
    # print("nHitOnRecMdcTrackWithMcParticleId:",len(nHitOnRecMdcTrackWithMcParticleId))
    # tot_recEvts = sum(1 for sublist in nHitOnRecMdcTrackWithMcParticleId if sublist is not None and sublist != {})
    # print("len rec rec",tot_recEvts)
    eff_list = []  # List[Optional[List[float]]], one list per event
    eff_err_list = []  # Flat list of all errors

    # loop over events
    for i in range(len(nHitOnMcParticle)):

        event_eff = None  # Default to None (no valid tracks)
        event_eff_err = None
        # print("i:", i)

        if nHitOnRecMdcTrackWithMcParticleId[i] != {}:

            event_eff = []  # Initialize list for this event
            event_eff_err = []

            #loop over tracks
            for trkid, rec_dict in nHitOnRecMdcTrackWithMcParticleId[i].items():
                for t_trackIndex, nSharedHits in rec_dict.items():

                    if t_trackIndex>=0 :

                        if t_trackIndex in nHitOnMcParticle[i] :
                            # print("gid:",type(gid))

                            nTruthHits = nHitOnMcParticle[i][t_trackIndex]

                            eff = nSharedHits / nTruthHits if nTruthHits > 0 else 0
                            eff_err = math.sqrt(eff * (1 - eff) / nTruthHits) if nTruthHits > 0 else 0

                            event_eff.append(eff * 100.0)  # Append efficiency to the list
                            event_eff_err.append(eff_err * 100.0)  # Append error to flat list

                        else:

                            print(f"Warning: trackIndex {t_trackIndex} not found in nHitOnMcParticle[{i}]")


        eff_list.append(event_eff)
        eff_err_list.append(event_eff_err)
    # eff_list = [eff if eff else None for eff in eff_list]

    return eff_list, eff_err_list

def hit_purity(evt: any) -> [list[float], list[float]]:
    """
    Calculate the hit purity for the track

    Return:
        hit purity: in %
        hit purity error: in %
    """
    nHitOnRecMdcTrackWithMcParticleId,_,_ = Match.get_nHitOnRecMdcTrackWithMcParticleId(evt)

    num_TotalRecHits = Match.get_nTotRecHits(evt)

    purity_list = []
    purity_err_list = []

    #loop over events
    for i in range(len(nHitOnMcParticle)):
        event_eff = None
        event_eff_err = None

        if nHitOnRecMdcTrackWithMcParticleId[i] != {}:
            event_eff = []
            event_eff_err = []

            for trkid, gid_dict in nHitOnRecMdcTrackWithMcParticleId[i].items():
                nTotalRecHits = num_TotalRecHits[i][trkid]

                for gid, nSharedHits in gid_dict.items():
                    if gid >= 0:
                        purity = nSharedHits / nTotalRecHits if nTotalRecHits > 0 else 0
                        event_eff.append(purity*100.)

                        purity_err = math.sqrt(purity * (1 - purity) / nTotalRecHits) if nTotalRecHits > 0 else 0
                        event_eff_err.append(purity_err*100.)



        purity_list.append(event_eff)
        purity_err_list.append(event_eff_err)

    return purity_list, purity_err_list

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

def trk_reco_eff(evt: any) -> [float, float]:
    """
    Calculate the track efficiency for the track

    Return:
        track efficiency: in %
        track efficiency error: in %
    """
    nEvents = Match.get_nEvents(evt)
    nRecTracks = Match.get_nRecTracks(evt)
    # print("nRecTracks:",len(nRecTracks))
    eff = sum(nRecTracks) / nEvents if nEvents > 0 else 0
    if eff <= 1:
        effErr = math.sqrt(eff* (1 - eff) / nEvents) if nEvents > 0 else 0
    else:
        effErr = math.sqrt(sum(nRecTracks)) / nEvents if nEvents > 0 else 0
        print(f" !!! Warning: track efficiency > 1, this may be due to the curling tracks.")

    return eff*100., effErr*100.

def norm_residual(evt: any):
    """
    Calculate the normalized residual for the track parameters
    """
    pass

def trk_pars_reso(evt: any):
    """
    Calculate the track parameters resolution for the track
    """
    pass

def clone_rate(evt: any):
    """
    Clone rate: number of clones divided by number of tracks
    """
    return 0

def fake_rate(evt: any):
    """
    Fake rate: number of fake tracks divided by number of tracks that are related to a particle
    """
    return 0

def trk_reco_charge_eff(evt: any):
    """
    Calculate the track charge efficiency for the track
    """
    nEvents = Match.get_nEvents(evt)
    nRecTracks = Match.get_nRecCorrectChargeTracks(evt)
    # print("nRecTracks:",len(nRecTracks))
    eff = sum(nRecTracks) / nEvents if nEvents > 0 else 0
    if eff <= 1:
        effErr = math.sqrt(eff* (1 - eff) / nEvents) if nEvents > 0 else 0
    else:
        effErr = math.sqrt(sum(nRecTracks)) / nEvents if nEvents > 0 else 0
        print(f" !!! Warning: track efficiency > 1, this may be due to the curling tracks.")

    return eff*100., effErr*100.

def wrong_charge_rate(evt: any):
    """
    Wrong charge rate: number of tracks with wrong charge divided by number of tracks
    """
    nEvents = Match.get_nEvents(evt)
    nRecTracks = Match.get_nRecWrongChargeTracks(evt)
    # print("nRecTracks:",len(nRecTracks))
    eff = sum(nRecTracks) / nEvents if nEvents > 0 else 0
    if eff <= 1:
        effErr = math.sqrt(eff* (1 - eff) / nEvents) if nEvents > 0 else 0
    else:
        effErr = math.sqrt(sum(nRecTracks)) / nEvents if nEvents > 0 else 0
        print(f" !!! Warning: track efficiency > 1, this may be due to the curling tracks.")

    return eff*100., effErr*100.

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