#pragma once

#include "MLTrackingAlgBase.h"
#include <Python.h>
#include <numpy/arrayobject.h>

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
    void inference(Tracks tracks, Hits hits);
    void storeTrack(Tracks tracks, Hits hits);
    void storeHits(int trackId, Hits hits, HitRefVec &hitRefVec);

    PyObject* m_pModule{nullptr};
    PyObject* m_pFunc{nullptr};
};
