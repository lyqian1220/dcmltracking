import pybes3 as p3
from src.utils.mdc_rec_truth_matcher import Match


if __name__ == "__main__":

    filename = "input.rec"

    f = p3.open(filename)

    evt = f["Event"]

    # list = Match.get_nRecTracks(evt)

    nhitOnMcParticle = Match.get_nHitOnMcParticle(evt, min_hits=7)
    print("nhitOnMcParticle:", len(nhitOnMcParticle))

    # nhitOnMcParticle_MC = Match.get_nHitOnMcParticle_with_MC(evt, min_hits=7)
    # print("nhitOnMcParticle_MC:", nhitOnMcParticle_MC[0])

    # nHitOnRecMdcTrackWithMcParticleId = Match.get_nHitOnRecMdcTrackWithMcParticleId(evt)
    # print("nHitOnRecMdcTrackWithMcParticleId:",len(nHitOnRecMdcTrackWithMcParticleId))

    # nTotalRecHits = Match.get_nTotRecHits(evt)
    # print("nTotalRecHits:",nTotalRecHits)
