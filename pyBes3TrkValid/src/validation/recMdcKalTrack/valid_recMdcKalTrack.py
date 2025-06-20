# Read and plot event start time with pybes3
import uproot
import pybes3 as p3
import matplotlib.pyplot as plt
import awkward as ak
import numpy as np
import matplotlib.pyplot as plt


def read_rec_file(file_name):
    """
    Read a REC file and return the event.
    Args:
        file_name (str): The name of the REC file
    Returns:
        data (dict): The data from the TREC file
    """
    
    p3.wrap_uproot()
    f = uproot.open(file_name)

    return f["Event"]

def plot(data):
    plt.hist(data, bins=100, histtype='step')
    return 

def read_recMdcKalTrack(event):
    """
    Read the Kalman track data from the REC file.
    Args:
        data (dict): The data from the REC file
    Returns:
        kalman_track (dict): The Kalman track data
        http://doxygen.ihep.ac.cn/BOSS/7.1.2/html/dc/daa/TRecMdcKalTrack_8h_source.html
    """
    
    # 指定要读取的事件范围
    entry_start = 0  # 起始事件编号
    entry_stop = 10  # 结束事件编号（不包括）
    #event.show(name_width=40)
    recEvent = event["TRecEvent"].arrays(entry_start=entry_start, entry_stop=entry_stop)

    
    recMdcKalTrackCol = event["TRecEvent/m_recMdcKalTrackCol"].array()
    #print(recEvent.fields)
    recMdcKalTrack0 = recMdcKalTrackCol[0]
    print(recMdcKalTrack0.fields)
    #mass_arr = recEvent["m_recMdcKalTrackCol/m_mass"].array()
    px = recMdcKalTrackCol.m_poca_p[0,:,:]
    py = recMdcKalTrackCol.m_poca_p[:,0,:]
    pz = recMdcKalTrackCol.m_poca_p[:,:,0]
    print(px, py, pz)

    trackId = recMdcKalTrackCol.m_trackId
    print('trackId', trackId)
    
    mass = recMdcKalTrackCol.m_mass
    print('mass', mass)

    ndf = recMdcKalTrackCol.m_ndf
    flatten_ndf = ak.flatten(ndf)
    print('ndf', flatten_ndf)
    # print size of ndf
    print('size of ndf', type(flatten_ndf), len(flatten_ndf))

    chi2 = recMdcKalTrackCol.m_chisq
    print('chi2', chi2)


if __name__ == "__main__":
    file_name = "/home/bes/zhangyao/workarea/713/Reconstruction/GenfitAlg/GenfitAlg-00-00-02/share/out.rec"
    event = read_rec_file(file_name)
    read_recMdcKalTrack(event)