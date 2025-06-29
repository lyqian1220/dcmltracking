#pragma once

#include "MLTrackingAlgBase.h"
#include <Python.h>

class MLTrackingAlg : public MLTrackingAlgBase
{
public:
    MLTrackingAlg(const std::string &name, ISvcLocator *pSvcLocator);
    virtual ~MLTrackingAlg();

    StatusCode initialize();
    StatusCode execute();
    StatusCode finalize();


private:
    bool initializeModel();
    void inference(Tracks& tracks, Hits& hits); 
    void storeTrack(const Tracks tracks, const Hits hits); 
    void storeHits(int trackId, const Hits& hits, HitRefVec &hitRefVec); 
    double min_max_normalize(double value, double min, double max);

    PyObject* mlModule{nullptr};
    PyObject* mlFunction{nullptr};
};
