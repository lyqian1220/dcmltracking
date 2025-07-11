///---------------------------------------------------------------------------//
/// Description: Read machine learning output to do fit
/// Author: Liyan Qian
///        Feng Miao
/// Created: 2025-06-28
///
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
    declareProperty("debug", debug = 0);
    declareProperty("betaThreshold", betaThreshold = 0.7);
    declareProperty("distanceThreshold", distanceThreshold = 1.);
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

    /// Initialize model
    if (!initializeModel())
    {
        return StatusCode::FAILURE;
    }

    return StatusCode::SUCCESS;
}

StatusCode MLTrackingAlg::finalize()
{
    MsgStream log(msgSvc(), name());
    log << MSG::INFO << "MLTrackingAlg finalize()" << endmsg;

    //Py_Finalize();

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

    /// inference
    inference();

    return StatusCode::SUCCESS;
}

bool MLTrackingAlg::initializeModel()
{

    Py_Initialize();

    /// site-packages
    if (!getEnvironment("MLTRACKINGENVROOT") || !getEnvironment("CATFINDERDIR") || !getEnvironment("MLTRACKINGALGROOT") || !getEnvironment("MLTRACKINGMODELROOT", modelRoot))
    {
        return false;
    }

    PyRun_SimpleString("import os");
    PyRun_SimpleString("import sys");
    PyRun_SimpleString("site_packages = os.environ.get('MLTRACKINGENVROOT', '') + '/lib/python3.11/site-packages'");
    PyRun_SimpleString("sys.path = [site_packages] + sys.path");
    PyRun_SimpleString("sys.path.insert(0, os.environ.get('MLTRACKINGALGROOT','') +'/src')");
    PyRun_SimpleString("sys.path.insert(0, os.environ.get('CATFINDERDIR', ''))");
    if (debug)
    {
        std::cout << "PyRun_SimpleString" << std::endl;
    }
    import_array();
    if (PyErr_Occurred())
    {
        PyErr_Print();
        std::cerr << "numpy.core.multiarray failed to import\n";
        return false;
    }

    /// import model and function
    mlModule = PyImport_ImportModule("cpp_infer_api");
    if (!mlModule)
    {
        PyErr_Print();
        std::cerr << "Cannot import module cpp_infer_api\n";
        return false;
    }

    mlFunction = PyObject_GetAttrString(mlModule, "run_direct_inference");
    if (!mlFunction || !PyCallable_Check(mlFunction))
    {
        PyErr_Print();
        std::cerr << "Cannot find function run_direct_inference\n";
        Py_DECREF(mlModule);
        return false;
    }

    return true;
}

bool MLTrackingAlg::getEnvironment(const char *environment, const char *defaultValue)
{
    // Check if the environment variable is set
    // If not set, print an error message and return false
    // If set, return true
    if (std::getenv(environment) == nullptr || std::getenv(environment)[0] == '\0')
    {
        std::cerr << "Environment variable " << environment << " not set! Using default value: " << defaultValue << std::endl;
        return false;
    }

    return true;
}

double MLTrackingAlg::normalize(double value, double min, double max)
{
    if (min >= max)
    {
        std::cerr << "MLTrackingAlg::normalize min >= max" << std::endl;
        return 1e9;
    }
    return (value - min) / (max - min);
}

void MLTrackingAlg::inference()
{
    /// Get event start time
    double t0 = 0.;
    SmartDataPtr<RecEsTimeCol> recEsTimeCol(eventSvc(), "/Event/Recon/RecEsTimeCol");
    if (recEsTimeCol && !recEsTimeCol->empty())
    {
        t0 = (*recEsTimeCol->begin())->getTest();
    }

    const int nFeatures = 7;

    /// Get Mdc digi
    MdcDigiVec mdcDigiVec = rawDataProviderSvc->getMdcDigiVec();
    std::vector<double> nodeFeatures;
    std::vector<int> gids;
    int nDigi = 0;
    for (auto iter = mdcDigiVec.begin(); iter != mdcDigiVec.end(); ++iter)
    {
        MdcDigi *mdcDigi = (*iter);
        int layer = MdcID::layer(mdcDigi->identify());
        int cell = MdcID::wire(mdcDigi->identify());
        int superLayer = mdcGeomSvc->Wire(layer, cell)->Lyr()->SLayer();
        int localLayer = layer % 4;

        double T0Walk = mdcCalibFunSvc->getT0(layer, cell) + mdcCalibFunSvc->getTimeWalk(layer, mdcDigi->getChargeChannel());
        double rawDriftTime = RawDataUtil::MdcTime(mdcDigi->getTimeChannel()) - t0 - T0Walk;
        double rawDriftDist = mdcCalibFunSvc->driftTimeToDist(rawDriftTime, layer, cell, 0, 0) / 10.; // mm->cm
        double rawDriftDistErr = mdcCalibFunSvc->getSigma(layer, cell, rawDriftDist * 10.) / 10.;     // mm->cm

        HepPoint3D east = mdcGeomSvc->Wire(layer, cell)->Backward() / 10.;
        HepPoint3D west = mdcGeomSvc->Wire(layer, cell)->Forward() / 10.;

        if (debug)
        {
            std::cout << " 1 " << normalize((east.x() + west.x()) / 2., 0, 100.) << std::endl;
            std::cout << " 2 " << normalize((east.y() + west.y()) / 2., 0, 100.) << std::endl;
            std::cout << " 3 " << normalize(rawDriftDist, -0.1, 1.6) << std::endl;
            std::cout << " 4 " << normalize(rawDriftDistErr, 0.005, 0.04) << std::endl;
            std::cout << " 5 " << normalize(superLayer, 0, 11) << std::endl;
            std::cout << " 6 " << normalize(layer, 0, 43) << std::endl;
            std::cout << " 7 " << normalize(localLayer, 0, 4) << std::endl;
            std::cout << " rawDriftDist " << rawDriftDist << " " << rawDriftDistErr << std::endl;
        }
        // Normalization
        nodeFeatures.push_back(normalize((east.x() + west.x()) / 2., 0, 100));
        nodeFeatures.push_back(normalize((east.y() + west.y()) / 2., 0, 100));
        nodeFeatures.push_back(normalize(rawDriftDist, -0.1, 1.6));
        nodeFeatures.push_back(normalize(rawDriftDistErr, 0.005, 0.04));
        nodeFeatures.push_back(normalize(superLayer, 0, 11));
        nodeFeatures.push_back(normalize(layer, 0, 43));
        nodeFeatures.push_back(normalize(localLayer, 0, 4));
        gids.push_back(mdcGeomSvc->Wire(layer, cell)->Id());

        nDigi++;
    }

    if (debug)
    {
        std::cout << "MLTrackingAlg nDigi = " << nDigi << std::endl;
        if (nDigi > 0)
        {
            std::cout << "MLTrackingAlg hit features: ";
            for (int i = 0; i < nDigi; ++i)
            {
                for (int j = 0; j < nFeatures; ++j)
                {
                    std::cout << nodeFeatures[i * nFeatures + j] << " ";
                }
                std::cout << std::endl;
            }
            std::cout << std::endl;
        }
    }

    npy_intp dims[1] = {nDigi};
    PyObject *py_gid = PyArray_SimpleNewFromData(1, dims, NPY_INT, gids.data());

    npy_intp featuresDims[] = {nDigi, nFeatures};
    PyObject *features = PyArray_SimpleNewFromData(2, featuresDims, NPY_FLOAT, nodeFeatures.data());

    PyObject *arguments = PyTuple_New(2);
    //PyTuple_SetItem(arguments, 0, PyUnicode_FromString(modelRoot));
    PyTuple_SetItem(arguments, 0, PyUnicode_FromString("/hpcfs/bes/mlgpu/miaofeng/GNN/besgnn/results_0530/run_1/"));
    PyTuple_SetItem(arguments, 1, features);
    //PyTuple_SetItem(arguments, 2, py_gid);
    //PyTuple_SetItem(arguments, 3, PyFloat_FromDouble(betaThreshold));
    //PyTuple_SetItem(arguments, 4, PyFloat_FromDouble(distanceThreshold));

    std::cout << __LINE__ << std::endl;
    PyObject *results = PyObject_CallObject(mlFunction, arguments);
    std::cout << __LINE__ << std::endl;

    if (!(results && PyArray_Check(results)))
    {
        PyErr_Print();
        std::cerr << "ERROR: MLTrackingAlg inference failed!" << std::endl;
        return;
    }

    PyArrayObject *array = (PyArrayObject *)results;
    std::cout << __LINE__ << std::endl;
    npy_intp nRows = PyArray_DIMS(array)[0];
    std::cout << __LINE__ << std::endl;
    npy_intp nColums = PyArray_DIMS(array)[1];
    std::cout << __LINE__ << std::endl;
    float *result = (float *)PyArray_DATA((PyArrayObject *)results);
    std::cout << __LINE__ << std::endl;

    if (debug)
    {
        std::cout << "MLTrackingAlg result: nRows=" << nRows << ", nColums=" << nColums << std::endl;
        if (nRows > 0)
        {
            std::cout << " features: " << std::endl;
            for (int i = 0; i < nRows; ++i)
            {
                for (int j = 0; j < nColums; ++j)
                    std::cout << result[i * nColums + j] << " ";
                std::cout << std::endl;
            }
            std::cout << std::endl;
        }
    }

    std::cout << __LINE__ << std::endl;
    // Group by recTrackId
    std::map<int, Track> trackMap;
    std::map<int, std::vector<Hit>> hitsMap;

    std::cout << __LINE__ << std::endl;
    for (int i = 0; i < nRows; ++i)
    {
        int idx = i * nColums;

        // Hit
        Hit hit;
        hit.gid = static_cast<int>(result[idx + 0]);
        int recTrackId = static_cast<int>(result[idx + 1]);
        hit.recTrackId = recTrackId;
        hitsMap[recTrackId].push_back(hit);

        // Track
        if (trackMap.find(recTrackId) == trackMap.end())
        {
            Track track;
            track.recTrackId = recTrackId;
            track.momX = result[idx + 2];
            track.momY = result[idx + 3];
            track.momZ = result[idx + 4];
            track.posX = result[idx + 5];
            track.posY = result[idx + 6];
            track.posZ = result[idx + 7];
            track.charge = static_cast<int>(result[idx + 8]) > 0 ? 1 : -1; // FIXME
            track.nHits = 0;
            trackMap[recTrackId] = track;
            if (debug)
            {
                std::cout << " track " << track.recTrackId << " " << track.momX << " " << track.momY << " " << track.momZ << std::endl;
            }
        }
        if (debug)
        {
            std::cout << " hit " << hit.gid << " " << hit.driftDist << " " << hit.driftDistErr << " " << hit.posZ << " " << hit.recTrackId << std::endl;
        }
    }

    // Put hits into it's track
    for (auto &pair : trackMap)
    {
        auto track = pair.second;
        auto it = hitsMap.find(track.recTrackId);
        if (it != hitsMap.end())
        {
            track.hits = it->second;
        }
        track.nHits = track.hits.size();
        storeTrack(track); // store to RecMdcTrackCol and RecMdcHitCol
    }

    Py_XDECREF(results);
    Py_XDECREF(arguments);
    Py_XDECREF(features);
} // end of inference
