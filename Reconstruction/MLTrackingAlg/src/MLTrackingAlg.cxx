////---------------------------------------------------------------------------//
////Description: Read machine learning output to do fit
////Author: Liyan Qian
////        Feng Miao
////Created: 20 June 2025
////Modified:
////Comment:
//
#define NPY_NO_DEPRECATED_API NPY_1_7_API_VERSION
#include "MLTrackingAlg.h"
#include "EvTimeEvent/RecEsTime.h"
#include "Identifier/MdcID.h"
#include "Identifier/Identifier.h"
#include "GaudiKernel/Bootstrap.h"
#include "GaudiKernel/IDataProviderSvc.h"
#include "GaudiKernel/IDataManagerSvc.h"
#include "GaudiKernel/ISvcLocator.h"
#include "GaudiKernel/RegistryEntry.h"
#include "GaudiKernel/SmartDataPtr.h"
#include "GaudiKernel/MsgStream.h"
#include "RawDataProviderSvc/IRawDataProviderSvc.h"
#include "RawEvent/RawDataUtil.h"
#include "MdcGeomSvc/IMdcGeomSvc.h"
#include "VertexFit/Helix.h"
#include <numpy/arrayobject.h>
#include "TVector3.h"

#include <fstream>

DECLARE_COMPONENT(MLTrackingAlg)

MLTrackingAlg::MLTrackingAlg(const std::string &name, ISvcLocator *pSvcLocator) : MLTrackingAlgBase(name, pSvcLocator)
{
    declareProperty("debug", debug = false);
}

MLTrackingAlg::~MLTrackingAlg()
{
    Py_XDECREF(mlModule);
    Py_XDECREF(mlFunction);
}

StatusCode MLTrackingAlg::initialize()
{
    MsgStream log(msgSvc(), name());
    log << MSG::INFO << "MLTrackingAlg initialize()" << endmsg;

    /// Initialize MLTrackingAlgBase
    if (MLTrackingAlgBase::initialize() != StatusCode::SUCCESS)
    {
        return StatusCode::FAILURE;
    }

    /// Initalize model
    if (!initializeModel()) {
        return StatusCode::FAILURE;
    }

    return StatusCode::SUCCESS;
}

StatusCode MLTrackingAlg::finalize()
{
    MsgStream log(msgSvc(), name());
    log << MSG::INFO << "MLTrackingAlg finalize()" << endmsg;

    Py_Finalize();

    return StatusCode::SUCCESS;
}

StatusCode MLTrackingAlg::execute()
{
    StatusCode sc;
    MsgStream log(msgSvc(), name());

    /// Execute MLTrackingAlgBase
    if (MLTrackingAlgBase::execute() != StatusCode::SUCCESS)
    {
        return StatusCode::FAILURE;
    }
    if( debug ){
        std::cout<<"run "<<eventHeader->runNumber()<<" event "<<eventHeader->eventNumber()<<std::endl;
    }

    /// inference
    inference();

    return StatusCode::SUCCESS;
}

bool MLTrackingAlg::initializeModel(){

    Py_Initialize();

    /// site-packages
    PyRun_SimpleString("import os");
    PyRun_SimpleString("import sys");
    PyRun_SimpleString("site_packages = os.environ.get('MLTRACKINGENVROOT', '') + '/lib/python3.11/site-packages'");
    PyRun_SimpleString("sys.path = [site_packages] + sys.path");
    PyRun_SimpleString("sys.path.insert(0, os.environ.get('MLTRACKINGALGROOT','') +'/src')");
    PyRun_SimpleString("sys.path.insert(0, os.environ.get('CATFINDERDIR', ''))");
    if(debug){
        std::cout<<"PyRun_SimpleString"<<std::endl;
    }
    import_array();
    if (PyErr_Occurred()) {
        PyErr_Print();
        std::cerr << "numpy.core.multiarray failed to import\n";
        return false;
    }

    /// import model and function
    mlModule = PyImport_ImportModule("cpp_infer_api");
    if (!mlModule) {
        PyErr_Print();
        std::cerr << "Cannot import module cpp_infer_api\n";
        return false;
    }

    mlFunction = PyObject_GetAttrString(mlModule, "run_direct_inference");
    if (!mlFunction || !PyCallable_Check(mlFunction)) {
        PyErr_Print();
        std::cerr << "Cannot find function run_direct_inference\n";
        Py_DECREF(mlModule);
        return false;
    }

    // Get model pt file path
    modelRoot = std::getenv("MLTRACKINGMODELROOT");
    if (nullptr == modelRoot || (0 == strlen(modelRoot))) {
        std::cerr << "Environment variable MLTRACKINGMODELROOT not set!" << std::endl;
        return false;
    }

    return true;
}

double MLTrackingAlg::normalize(double value, double min, double max) {
    if (value < min) value = min;
    if (value > max) value = max;
    return (value - min) / (max - min);
}

void MLTrackingAlg::inference()
{
    /// Get event start time
    double t0=0.;
    SmartDataPtr<RecEsTimeCol> recEsTimeCol(eventSvc(),"/Event/Recon/RecEsTimeCol");
    if(recEsTimeCol && !recEsTimeCol->empty()){
        t0 = (*recEsTimeCol->begin())->getTest();
    }

    /// Get Mdc digi
    MdcDigiVec mdcDigiVec = rawDataProviderSvc->getMdcDigiVec();
    std::vector<double> node_features;
    std::vector<int> gids;
    std::vector<double> rawDriftDists;
    std::vector<double> rawDriftDistErrs;
    int nDigi = 0;
    for (auto iter = mdcDigiVec.begin(); iter != mdcDigiVec.end(); ++iter) {
        MdcDigi* mdcDigi = (*iter);
        int layer = MdcID::layer(mdcDigi->identify());
        int cell = MdcID::wire(mdcDigi->identify());
        int superLayer = mdcGeomSvc->Wire(layer, cell)->Lyr()->SLayer();
        int localLayer = layer % 4;

        double T0Walk = mdcCalibFunSvc->getT0(layer, cell)
            + mdcCalibFunSvc->getTimeWalk(layer, mdcDigi->getChargeChannel());
        double rawDriftTime = RawDataUtil::MdcTime(mdcDigi->getTimeChannel()) - t0 - T0Walk;
        double rawDriftDist = mdcCalibFunSvc->driftTimeToDist(rawDriftTime, layer, cell, 0, 0) / 10.; // mm->cm
        double rawDriftDistErr = mdcCalibFunSvc->getSigma(layer, cell, rawDriftDist * 10.) / 10.; // mm->cm

        HepPoint3D east = mdcGeomSvc->Wire(layer, cell)->Backward() / 10.;
        HepPoint3D west = mdcGeomSvc->Wire(layer, cell)->Forward() / 10.;

        // Normalization
        node_features.push_back(normalize( (east.x() + west.x()) / 2., 0, 100));
        node_features.push_back(normalize( (east.y() + west.y()) / 2., 0, 100));
        node_features.push_back(normalize(rawDriftDist, -0.1, 1.6));
        node_features.push_back(normalize(rawDriftDistErr, 0.005, 0.04));
        node_features.push_back(normalize(superLayer, 0, 11));
        node_features.push_back(normalize(layer, 0, 43));
        node_features.push_back(normalize(localLayer, 0, 4));

        gids.push_back(mdcGeomSvc->Wire(layer, cell)->Id());
        rawDriftDists.push_back(rawDriftDist);
        rawDriftDistErrs.push_back(rawDriftDistErr);

        nDigi++;
    }

    if(debug){
        std::cout << "MLTrackingAlg nDigi = " << nDigi << std::endl;
        if (nDigi > 0) {
            std::cout << "MLTrackingAlg first hit features: ";
            for (int i = 0; i < 7; ++i) std::cout << node_features[i] << " ";
            std::cout << std::endl;
        }
    }

    Py_INCREF(Py_None);
    PyObject* edges = Py_None;


    // Construct the numpy array of gid, driftDist, and driftDistErr
    npy_intp features_dims[] = {nDigi, 7};
    PyObject* features = PyArray_SimpleNewFromData(2, features_dims, NPY_FLOAT, node_features.data());
    std::vector<long> batch(nDigi, 0);
    npy_intp batch_dims[] = {nDigi};
    PyObject* batchData = PyArray_SimpleNewFromData(1, batch_dims, NPY_LONG, batch.data());
    npy_intp dims[1] = { nDigi };

    PyObject* arguments = PyTuple_New(7);
    PyTuple_SetItem(arguments, 0, PyUnicode_FromString(modelRoot));
    PyTuple_SetItem(arguments, 1, features);
    PyTuple_SetItem(arguments, 2, edges);
    PyTuple_SetItem(arguments, 3, batchData);
    PyTuple_SetItem(arguments, 4, PyArray_SimpleNewFromData(1, dims, NPY_INT, gids.data()));
    PyTuple_SetItem(arguments, 5, PyArray_SimpleNewFromData(1, dims, NPY_INT, rawDriftDists.data()));
    PyTuple_SetItem(arguments, 6, PyArray_SimpleNewFromData(1, dims, NPY_INT, rawDriftDistErrs.data()));

    PyObject* results = PyObject_CallObject(mlFunction, arguments);

    if (!(results && PyArray_Check(results))) {
        PyErr_Print();
        std::cerr<<"ERROR: MLTrackingAlg inference failed!"<<std::endl;
        return;
    }

    PyArrayObject* array = (PyArrayObject*)results;
    npy_intp nRows = PyArray_DIMS(array)[0];
    npy_intp nCols = PyArray_DIMS(array)[1];
    float* result = (float*)PyArray_DATA((PyArrayObject*)results);

    if(debug){
        std::cout << "MLTrackingAlg result: nRows=" << nRows << ", nCols=" << nCols << std::endl;
        if (nRows > 0) {
            std::cout << " First row: ";
            for (int i = 0; i < nCols; ++i) std::cout << result[i] << " ";
            std::cout << std::endl;
        }
    }

    // Group by recTrackId
    std::map<int, Track> trackMap;
    std::map<int, std::vector<Hit>> hitsMap;

    for (int i = 0; i < nRows; ++i) {
        int idx = i * nCols;
        int recTrackId = static_cast<int>(result[idx + 4]);

        // Hit
        Hit hit;
        hit.gid = static_cast<int>(result[idx + 0]);
        hit.driftDist = result[idx + 1];
        hit.driftDistErr = result[idx + 2];
        hit.posZ = result[idx + 3];
        hit.recTrackId = recTrackId;
        hitsMap[recTrackId].push_back(hit);

        // Track
        if (trackMap.find(recTrackId) == trackMap.end()) {
            Track track;
            track.recTrackId = recTrackId;
            track.momX = result[idx + 5];
            track.momY = result[idx + 6];
            track.momZ = result[idx + 7];
            track.posX = result[idx + 8];
            track.posY = result[idx + 9];
            track.posZ = result[idx + 10];
            track.charge = static_cast<int>(result[idx + 11])  > 0 ? 1:-1;//FIXME
            track.nHits = 0;
            trackMap[recTrackId] = track;
            if(debug){
                std::cout<<" track "<<track.recTrackId<<" "<<track.momX<<" "<<track.momY<<" "<<track.momZ<<std::endl;
            }
        }
        if(debug){
            std::cout<<" hit "<<hit.gid<<" "<<hit.driftDist<<" "<<hit.driftDistErr<<" "<<hit.posZ<<" "<<hit.recTrackId<<std::endl;
        }
    }

    // Put hits into it's track
    for (auto& pair : trackMap)
    {
        auto track = pair.second;
        auto it = hitsMap.find(track.recTrackId);
        if (it != hitsMap.end())
        {
            track.hits = it->second;
        }
        track.nHits = track.hits.size();
        storeTrack(track);// store to RecMdcTrackCol and RecMdcHitCol
    }

    Py_XDECREF(results);
    Py_XDECREF(arguments);
    Py_XDECREF(features);
    Py_XDECREF(batchData);
}// end of inference
