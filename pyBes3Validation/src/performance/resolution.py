import pybes3 as p3
import numpy as np
import matplotlib.pyplot as plt
from src.utils.helix import Helix

#-----------------------
tradFile = "/scratchfs/atlas/lyqian1220/dataset4ML/pargun_one/dump_Rec/10w_test_decay/out.rec"
mlFile = "/afs/ihep.ac.cn/users/l/lyqian1220/sharefs/fit/evt_all.rec"
param_names = ['dr', 'phi0', 'kappa', 'dz', 'tanλ']
#-----------------------

tradF = p3.open(f"{tradFile}")
tradEvt = tradF["Event"]
recMdcKalTrackCol= tradEvt["TRecEvent/m_recMdcKalTrackCol"].array()
mcParticleCol = tradEvt["TMcEvent/m_mcParticleCol"].array()

#mlF = p3.open(f"{mlFile}")
#mlEvt = mlF["Event"]
#fit_ml = mlEvt["TRecEvent/m_recMdcKalTrackCol"].array()
#print("fields:",kal_ml.m_zhelix_e)

helix_truth = []
for mc_particle in mcParticleCol:
    helix_truth.append(Helix.from_mc_particle(mc_particle).a.tolist())

## i=0
#differences = []
#for kal_trad_sublist, kal_ml_sublist, mcPar in zip(kal_trad.m_zhelix_e.to_list(), kal_ml.m_zhelix_e.to_list(), helix_truth):
#    if not kal_ml_sublist or not kal_trad_sublist or kal_trad_sublist is None or kal_ml_sublist is None:
#        continue
#
#    kalPar_trad = kal_trad_sublist[0]
#    kalPar_ml = kal_ml_sublist[0]  # 展平
#    if len(kalPar_ml) or len(kalPar_trad)!= 5:
#        continue
#
#    param_0 = [ for k, m in zip(kalPar, mcPar)]
#    param0.append(param_0)
#
#    diff = [k - m for k, m in zip(kalPar, mcPar)]
#    differences.append(diff)
#
#differences_array = np.array(differences)
#
#fig, axs = plt.subplots(5, 1, figsize=(10, 30))
#
## Plotting the differences for each parameter
#for i, param_name in enumerate(param_names):
#    axs[i].hist(differences_array[:, i], bins=30, edgecolor='black', alpha=0.7)
#    axs[i].set_title(f'Difference in {param_name}')
#    axs[i].set_xlabel('Difference')
#    axs[i].set_ylabel('Frequency')
#    axs[i].grid(True)
#
#plt.tight_layout()
#
#plt.savefig("diffs.png")
