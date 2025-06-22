# Simulation ML dataset of sim track

## Generate simulation job options for each particle type
* generate_sim_job.py
    Setup number of events and output directory. Defalut is 10000 and current directory
* use run.mac in this directory


## Submit simulation job options
boss.condor sim_e.txt
boss.condor sim_ep.txt
boss.condor sim_mu.txt
boss.condor sim_mup.txt
boss.condor sim_pion.txt
boss.condor sim_pion.txt
boss.condor sim_kaon.txt
boss.condor sim_kaon.txt
boss.condor sim_proton.txt
boss.condor sim_anti_proton.txt
