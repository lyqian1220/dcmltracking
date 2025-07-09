import uproot
import numpy as np


def read_root_file(file_name):
    """
    Read a ROOT file and return the data.
    Args:
        file_name (str): The name of the ROOT file
    Returns:
        data (dict): The data from the ROOT file
    """
    
    data = []
    with uproot.open(file_name) as f:
        for key in f.keys():
            print(key)
            data.append(key)
    return data

def test():
    """
    Test the functions in this module.
    """
    
    data = read_root_file("../../data/case_pipijpsi/ana.root")
    print(data)
    
    print("Test passed.")
    
    
    
if __name__ == "__main__":
    test()