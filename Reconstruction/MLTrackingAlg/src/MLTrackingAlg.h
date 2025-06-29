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
    void inference();
    double normalize(double value, double min, double max);

    PyObject* mlModule{nullptr};
    PyObject* mlFunction{nullptr};
    const char* modelRoot;
};
