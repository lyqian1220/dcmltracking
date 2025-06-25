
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