#pragma once

#include "MLTrackingAlgBase.h"
#include <Python.h>

class IBesTimerSvc;
class BesTimer;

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

    float betaThreshold{0.7};
    float distanceThreshold{1.0};
    string pythonEnvPath{""};
    string modelPath{""};
    string configPath{""};
    string runTimeSrcPath{""};

    IBesTimerSvc* timerSvc;
    BesTimer* timer[2];

};
