#pragma once

#include "MLTrackingAlgBase.h"


class MLTrackingAlg : public MLTrackingAlgBase
{
public:
    MLTrackingAlg(const std::string &name, ISvcLocator *pSvcLocator);
    StatusCode initialize();
    StatusCode execute();
    StatusCode finalize();

private:
    void storeTrack(Tracks tracks, Hits hits);
    void storeHits(int trackId, Hits hits, HitRefVec &hitRefVec);

};
