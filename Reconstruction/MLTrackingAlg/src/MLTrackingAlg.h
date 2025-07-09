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
    bool getEnvironment(const char* environment, const char *defaultValue = nullptr);

    PyObject* mlModule{nullptr};
    PyObject* mlFunction{nullptr};

    const char* modelRoot;
    float betaThreshold{0.7};
    float distanceThreshold{1.0};
};
