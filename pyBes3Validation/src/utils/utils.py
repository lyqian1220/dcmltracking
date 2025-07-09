
def get_charge_from_pdg(pdg_code):
    """
    Get the charge of a particle from its PDG code.

    Args:
        pdg_code (int): The PDG code of the particle.

    Returns:
        int: The charge of the particle (-1, 0, or +1).
    """
    #FIXME: This function assumes PDG codes are integers where:
    if pdg_code == 0:
        return 0
    elif pdg_code > 0:
        return 1
    else:
        return -1

def get_particle_id_from_track_index(track_index: int, **kwargs) -> int:
    """
    Get the particle ID from the track index.

    Args:
        track_index (int): The index of the track.
        track_ids (list): A list of particle IDs corresponding to the tracks.

    Returns:
        int: The particle ID corresponding to the given track index.
    """
    if track_index >= 1000:
        track_index -= 1000

    return track_index