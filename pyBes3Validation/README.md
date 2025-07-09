# PyBes3TrkValid

This project is a BES3 tracking performance package based on pybes3[https://code.ihep.ac.cn/mrli/pybes3]

## Introduction

BESIII Offline Software System (BOSS) is lack of many tracking-related variable, such as isFake, isClone and matched MC particle, we have to use a Gaudi analysis algorithm to yield informaction from .dst or .rec file.

We aim to simplify the data-processing and develop a user-friendly package for BESIII tracking analysts.


## Milestones
- [ ] A Class for track-parctile matching.
    - RecTrack Class for reconstructed tracks
    - McParticle Class for MC particle
    - Outputs are two TTrees with track-level and event-level. The track flags of isFake and isClone should be also create (requirements could be changed by users).

- [ ] A Class with Functions for calculating tracking-related variables. (i.e. Follows Belle GNN paper[https://doi.org/10.48550/arXiv.2411.13596])
    - Hit efficiency:
    - Hit purity:
    - Track efficiency:
    - Track charge efficiency:
    - Track finding purity:
    - Clone rate:
    - Fake rate:
    - Wrong charge rate:
    - Normalized track parameter residuals:
    - Track parameter resolution:

- [ ] A automatical script for tracking performances evaluation.
