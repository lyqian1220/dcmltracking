////---------------------------------------------------------------------------//
////Description: Read machine learning output to do fit
////Author: Liyan Qian
////        Feng Miao 
////Created: 4.28.2025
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

    // TODO get MdcDigi and call ML tracking model to do the inference and get tracks and hits
    Tracks tracks;
    Hits inputHits;

    inference(tracks, inputHits);
    
    storeTrack(tracks, inputHits);
    
    return StatusCode::SUCCESS;
}

bool MLTrackingAlg::initializeModel(){

    Py_Initialize();

    /// site-packages
    PyRun_SimpleString("import os");
    PyRun_SimpleString("import sys");
    PyRun_SimpleString("site_packages = os.environ.get('MLTRACKINGENVROOT', '') + '/lib/python3.11/site-packages'");
    PyRun_SimpleString("sys.path = [site_packages] + sys.path");
    PyRun_SimpleString("sys.path.insert(0, os.environ.get('MLTRACKINGPYDIR', ''))");
    PyRun_SimpleString("sys.path.insert(0, os.environ.get('CATFINDERDIR', ''))");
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
    return true;
}

double MLTrackingAlg::min_max_normalize(double value, double min, double max) {
    if (value < min) value = min;
    if (value > max) value = max;
    return (value - min) / (max - min);
}

void MLTrackingAlg::inference(Tracks& tracks, Hits& hits)
{
    double t0=0.;
    SmartDataPtr<RecEsTimeCol> recEsTimeCol(eventSvc(),"/Event/Recon/RecEsTimeCol");
    if(recEsTimeCol && !recEsTimeCol->empty()){
        t0 = (*recEsTimeCol->begin())->getTest();
    }
    int nDigi = 0;
    MdcDigiVec mdcDigiVec = rawDataProviderSvc->getMdcDigiVec();
    std::vector<double> node_features;
    std::vector<int> gids;
    std::vector<double> rawDriftDists;
    std::vector<double> rawDriftDistErrs;
    for (auto iter = mdcDigiVec.begin(); iter != mdcDigiVec.end(); ++iter) {
    MdcDigi* mdcDigi = (*iter);
    int layer = static_cast<int>(MdcID::layer(mdcDigi->identify()));
    int cell = static_cast<int>(MdcID::wire(mdcDigi->identify()));
    int superLayer = static_cast<int>(mdcGeomSvc->Wire(layer, cell)->Lyr()->SLayer());
    int globalLayer = layer;
    int localLayer = layer % 4;

    double T0Walk = mdcCalibFunSvc->getT0(layer, cell)
        + mdcCalibFunSvc->getTimeWalk(layer, mdcDigi->getChargeChannel());
    double rawDriftTime = RawDataUtil::MdcTime(mdcDigi->getTimeChannel()) - t0 - T0Walk;
    double rawDriftDist = mdcCalibFunSvc->driftTimeToDist(rawDriftTime, layer, cell, 0, 0) / 10.; // mm->cm
    double rawDriftDistErr = mdcCalibFunSvc->getSigma(layer, cell, rawDriftDist * 10.) / 10.; // mm->cm

    HepPoint3D eastP = mdcGeomSvc->Wire(layer, cell)->Backward() / 10.;
    HepPoint3D westP = mdcGeomSvc->Wire(layer, cell)->Forward() / 10.;
    double middleX = (eastP.x() + westP.x()) / 2.;
    double middleY = (eastP.y() + westP.y()) / 2.;

    // Normalization/Scaling
    double normMiddleX = min_max_normalize(middleX, 0, 100);
    double normMiddleY = min_max_normalize(middleY, 0, 100);
    double normRawDriftDist = min_max_normalize(rawDriftDist, -0.1, 1.6);
    double normRawDriftDistErr = min_max_normalize(rawDriftDistErr, 0.005, 0.04);
    double normSuperLayer = min_max_normalize(superLayer, 0, 11);
    double normGlobalLayer = min_max_normalize(globalLayer, 0, 43);
    double normLocalLayer = min_max_normalize(localLayer, 0, 4);

    node_features.push_back(normMiddleX);
    node_features.push_back(normMiddleY);
    node_features.push_back(normRawDriftDist);
    node_features.push_back(normRawDriftDistErr);
    node_features.push_back(normSuperLayer);
    node_features.push_back(normGlobalLayer);
    node_features.push_back(normLocalLayer);

    gids.push_back(mdcGeomSvc->Wire(layer, cell)->Id());
    rawDriftDists.push_back(rawDriftDist);
    rawDriftDistErrs.push_back(rawDriftDistErr);

    nDigi++;
}

    std::cout << "[DEBUG] nDigi = " << nDigi << std::endl;
    if (nDigi > 0) {
        std::cout << "[DEBUG] First hit features: ";
        for (int i = 0; i < 7; ++i) std::cout << node_features[i] << " ";
        std::cout << std::endl;
    }

    npy_intp feat_dims[] = {nDigi, 7};
    PyObject* py_feat = PyArray_SimpleNewFromData(2, feat_dims, NPY_FLOAT, node_features.data());

    Py_INCREF(Py_None);
    PyObject* py_edges = Py_None;

    std::vector<long> batch(nDigi, 0);
    npy_intp batch_dims[] = {nDigi};
    PyObject* py_batch = PyArray_SimpleNewFromData(1, batch_dims, NPY_LONG, batch.data());
    
    // Construct the numpy array of gid, driftDist, and driftDistErr
    npy_intp dims[1] = { nDigi };
    PyObject* py_gid = PyArray_SimpleNewFromData(1, dims, NPY_INT, gids.data());
    PyObject* py_driftDist = PyArray_SimpleNewFromData(1, dims, NPY_FLOAT, rawDriftDists.data());
    PyObject* py_driftDistErr = PyArray_SimpleNewFromData(1, dims, NPY_FLOAT, rawDriftDistErrs.data());


    PyObject* pArgs = PyTuple_New(7);
    const char* model_root = std::getenv("MLTRACKINGMODELROOT");
    if (!model_root) {
        std::cerr << "Environment variable MLTRACKINGMODELROOT not set!" << std::endl;
    }
    PyTuple_SetItem(pArgs, 0, PyUnicode_FromString(model_root));
    PyTuple_SetItem(pArgs, 1, py_feat);
    PyTuple_SetItem(pArgs, 2, py_edges);
    PyTuple_SetItem(pArgs, 3, py_batch);
    PyTuple_SetItem(pArgs, 4, py_gid);
    PyTuple_SetItem(pArgs, 5, py_driftDist);
    PyTuple_SetItem(pArgs, 6, py_driftDistErr);

    PyObject* pResult = PyObject_CallObject(mlFunction, pArgs);

    if (pResult && PyArray_Check(pResult)) {
        PyArrayObject* arr = (PyArrayObject*)pResult;
        float* result = (float*)PyArray_DATA(arr);
        npy_intp nRows = PyArray_DIMS(arr)[0];
        npy_intp nCols = PyArray_DIMS(arr)[1];
        std::cout << "[DEBUG] Python result shape: nRows=" << nRows << ", nCols=" << nCols << std::endl;
        if (nRows > 0) {
            std::cout << "[DEBUG] First row: ";
            for (int i = 0; i < nCols; ++i) std::cout << result[i] << " ";
            std::cout << std::endl;
        }
        // Group by recTrackId
        std::map<int, Track> track_map;
        std::map<int, std::vector<Hit>> hit_map;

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
            hit_map[recTrackId].push_back(hit);

            // Track
            if (track_map.find(recTrackId) == track_map.end()) {
                Track track;
                track.recTrackId = recTrackId;
                track.momX = result[idx + 5];
                track.momY = result[idx + 6];
                track.momZ = result[idx + 7];
                track.posX = result[idx + 8];
                track.posY = result[idx + 9];
                track.posZ = result[idx + 10];
                track.charge = static_cast<int>(result[idx + 11]);
                track.nHits = 0; 
                track_map[recTrackId] = track;
            }
        }

        // Count the nHits of each track and generate tracks/hits
        tracks.clear();
        hits.clear();
        for (auto& kv : hit_map) {
            int recTrackId = kv.first;
            auto& hitvec = kv.second;
            track_map[recTrackId].nHits = hitvec.size();
            tracks.push_back(track_map[recTrackId]);
            hits.insert(hits.end(), hitvec.begin(), hitvec.end());
        }

        std::cout << "MLTrackingAlg::inference: Found " << tracks.size() << " tracks" << std::endl;
        for (const auto& track : tracks) {
            std::cout << "TrackId: " << track.recTrackId
                      << " nHits: " << track.nHits
                      << " mom=(" << track.momX << "," << track.momY << "," << track.momZ << ")"
                      << " pos=(" << track.posX << "," << track.posY << "," << track.posZ << ")"
                      << " charge: " << track.charge << std::endl;
            for (const auto& hit : hits) {
                if (hit.recTrackId == track.recTrackId) {
                    std::cout << "  Hit gid: " << hit.gid
                              << " driftDist: " << hit.driftDist
                              << " driftDistErr: " << hit.driftDistErr
                              << " posZ: " << hit.posZ
                              << std::endl;
                }
            }
        }


    } else {
        PyErr_Print();
        std::cerr << "There is an error during inference\n";
    }

    Py_XDECREF(pResult);
    Py_XDECREF(pArgs);
    Py_XDECREF(py_feat);
    Py_XDECREF(py_batch);
}

void MLTrackingAlg::storeTrack(const Tracks tracks, const Hits hits)
{
    for (const auto &track : tracks)
    {
        if (debug)
        {
            std::cout << "Track " << track.recTrackId << std::endl;
        }

        RecMdcTrack *recMdcTrack = new RecMdcTrack();
        convertToRecMdcTrack(track, *recMdcTrack);

        HitRefVec hitRefVec;
        storeHits(track.recTrackId, hits, hitRefVec);
        recMdcTrack->setVecHits(hitRefVec);
        recMdcTrackCol->push_back(recMdcTrack);
    }
}

void MLTrackingAlg::storeHits(int currentTrackId, const Hits& hits, HitRefVec &hitRefVec)
{
    for (const Hit &hit : hits)
    {
        if (hit.recTrackId != currentTrackId) continue;

        RecMdcHit *recMdcHit = new RecMdcHit();
        convertToRecMdcHit(hit, *recMdcHit);
        recMdcHitCol->push_back(recMdcHit);
        hitRefVec.push_back(SmartRef<RecMdcHit>(recMdcHit));
    }
}
 // end of storeHits
