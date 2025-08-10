///---------------------------------------------------------------------------//
/// Description: Read machine learning output to do fit
/// Authors: Yao Zhang <zhangyao@ihep.ac.cn>
///          Liyan Qian
///          Feng Miao
/// Created: 2025-06-28
///
#define NPY_NO_DEPRECATED_API NPY_1_7_API_VERSION
#include "MLTrackingAlg.h"
#include "BesTimerSvc/BesTimer.h"
#include "BesTimerSvc/IBesTimerSvc.h"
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
#include "MdcTrackHelper/MdcTrackUtil.h"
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
    declareProperty("pythonEnvPath", pythonEnvPath = "");
    declareProperty("runTimeSrcPath", runTimeSrcPath = "");
    declareProperty("modelPath", modelPath = "");
    declareProperty("configPath", configPath = "");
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

    StatusCode sc = service("BesTimerSvc", timerSvc, true);
    if (sc.isFailure())
    {
        log << MSG::WARNING << " Unable to locate BesTimerSvc" << endmsg;
        return StatusCode::FAILURE;
    }
    timer[0] = timerSvc->addItem("Execution");
    timer[0]->propName("total");
    timer[1] = timerSvc->addItem("Execution");
    timer[1]->propName("prediction");

    return StatusCode::SUCCESS;
}

StatusCode MLTrackingAlg::finalize()
{
    MsgStream log(msgSvc(), name());
    log << MSG::INFO << "MLTrackingAlg finalize()" << endmsg;

    // Py_Finalize();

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
    if (debug)
    {
        timer[0]->start();
    }

    /// inference
    inference();

    if (debug)
    {
        timer[0]->stop();
        std::cout << " total time " << timer[0]->elapsed() << std::endl;
    }

    return StatusCode::SUCCESS;
}

bool MLTrackingAlg::initializeModel()
{

    Py_Initialize();

    std::string pythonCode = "import os; import sys; sys.stdout = os.fdopen(1, 'w', buffering=1); " // 1 == fileno(stdout)
                             "site_packages = '" +
                             pythonEnvPath + "'; "
                                             "sys.path = [site_packages] + sys.path; "
                                             "sys.path.insert(0,'" +
                             runTimeSrcPath + "');";
    PyRun_SimpleString(pythonCode.c_str());
    if (debug)
    {
        std::cout << " pythonEnvPath: " << pythonEnvPath << std::endl;
        std::cout << " runTimeSrcPath: " << runTimeSrcPath << std::endl;
        PyRun_SimpleString("print('sys.path:', sys.path)");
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
    std::map<int, MdcDigi *> digiMap; //<gid,MdcDigi*>
    // sort MdcDigiVec by gid
    MdcTrackUtil::instance()->sortMdcDigiVec(mdcDigiVec);
    std::vector<float> nodeFeatures;
    std::vector<int> gids;
    int nDigi = 0;
    int nDigiOnTrack = 0;
    for (auto iter = mdcDigiVec.begin(); iter != mdcDigiVec.end(); ++iter)
    {
        MdcDigi *mdcDigi = (*iter);
        int layer = MdcID::layer(mdcDigi->identify());
        int wire = MdcID::wire(mdcDigi->identify());
        int superLayer = (int)layer / 4;
        int localLayer = layer % 4;
        int gid = mdcGeomSvc->Wire(layer, wire)->Id();
        digiMap[gid] = mdcDigi; // store MdcDigi by gid

        double T0Walk = mdcCalibFunSvc->getT0(layer, wire) + mdcCalibFunSvc->getTimeWalk(layer, mdcDigi->getChargeChannel());
        double rawDriftTime = RawDataUtil::MdcTime(mdcDigi->getTimeChannel()) - t0 - T0Walk;
        double rawDriftDist = 0.1 * mdcCalibFunSvc->driftTimeToDist(rawDriftTime, layer, wire, 0, 0); // mm->cm
        int lrCalib = 2;                                                                              // lr unknown
        int adc = mdcDigi->getChargeChannel();
        double rawDriftDistErr = 0.1 * mdcCalibFunSvc->getSigma(layer, lrCalib, rawDriftDist * 10., 0, 0, 0, adc); // mm->cm
        HepPoint3D east = mdcGeomSvc->Wire(layer, wire)->Backward() / 10.;
        HepPoint3D west = mdcGeomSvc->Wire(layer, wire)->Forward() / 10.;

        if (debug)
        {
            if (mdcDigi->getTrackIndex() >= 0)
            {
                nDigiOnTrack++;
            }

            std::cout << " 0 layer " << layer << " wire " << wire << std::endl;
            std::cout << " 1 midWest " << normalize((east.x() + west.x()) / 2., 0, 100.) << std::endl;
            std::cout << " 2 midEast " << normalize((east.y() + west.y()) / 2., 0, 100.) << std::endl;
            std::cout << " 3 rawDriftDist " << normalize(rawDriftDist, -0.1, 1.6) << std::endl;
            std::cout << " 4 rawDriftDistErr " << normalize(rawDriftDistErr, 0.005, 0.04) << std::endl;
            std::cout << " 5 slayer" << normalize(superLayer, 0, 11) << std::endl;
            std::cout << " 6 layer " << normalize(layer, 0, 43) << std::endl;
            std::cout << " 7 localLayer " << normalize(localLayer, 0, 4) << std::endl;
            std::cout << " rawDriftDist " << rawDriftDist << " " << rawDriftDistErr << std::endl;
            std::cout << std::endl;
        }

        // Normalization
        nodeFeatures.push_back(normalize((east.x() + west.x()) / 2., 0, 100));
        nodeFeatures.push_back(normalize((east.y() + west.y()) / 2., 0, 100));
        nodeFeatures.push_back(normalize(rawDriftDist, -0.1, 1.6));
        nodeFeatures.push_back(normalize(rawDriftDistErr, 0.005, 0.04));
        nodeFeatures.push_back(normalize(superLayer, 0, 11));
        nodeFeatures.push_back(normalize(layer, 0, 43));
        nodeFeatures.push_back(normalize(localLayer, 0, 4));
        gids.push_back(mdcGeomSvc->Wire(layer, wire)->Id());

        nDigi++;
    }

    if (debug && nDigi > 0)
    {
        std::cout << "MLTrackingAlg nDigi = " << nDigi << std::endl;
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

    npy_intp featuresDims[] = {nDigi, nFeatures};
    PyObject *featuresForArgument = PyArray_SimpleNewFromData(2, featuresDims, NPY_FLOAT, nodeFeatures.data()); // 2 for dimension

    npy_intp dims[1] = {nDigi};
    PyObject *gidsForArgument = PyArray_SimpleNewFromData(1, dims, NPY_INT, gids.data());

    int nArguments = 5; // modelPath, features and gids
    PyObject *arguments = PyTuple_New(nArguments);
    PyTuple_SetItem(arguments, 0, PyUnicode_FromString(modelPath.c_str()));
    PyTuple_SetItem(arguments, 1, PyUnicode_FromString(configPath.c_str()));
    PyTuple_SetItem(arguments, 2, featuresForArgument);
    PyTuple_SetItem(arguments, 3, gidsForArgument);
    PyTuple_SetItem(arguments, 4, debug ? Py_True : Py_False);

    if (debug)
    {
        timer[1]->start();
    }

    PyObject *results = PyObject_CallObject(mlFunction, arguments);

    if (debug)
    {
        timer[1]->stop();
    }

    if (!(results && PyArray_Check(results)))
    {
        PyErr_Print();
        std::cerr << "ERROR: MLTrackingAlg inference failed!" << std::endl;
        return;
    }

    PyArrayObject *array = (PyArrayObject *)results;

    npy_intp nRows = PyArray_DIMS(array)[0];
    npy_intp nColumns = PyArray_DIMS(array)[1];

    if (debug)
    {
        std::cout << "Error: got result type " << PyArray_TYPE(array) << std::endl;
    }
    // Ensure the array is of type double
    // if (PyArray_TYPE(array) != NPY_DOUBLE)
    //{
    //    std::cerr << "Error: Expected NPY_DOUBLE, got " << PyArray_TYPE(array) << std::endl;
    //    return;
    //}

    // Get the data pointer: recTrackId, gid, momX, momY, momZ, posX, posY, posZ, charge, predicted_betas
    double *result = (double *)PyArray_DATA(array);

    if (debug)
    {
        std::cout << "cpp_infer_api return dtype: " << PyArray_TYPE(array) << std::endl;
        std::cout << "result: nRows " << nRows << std::endl;

        for (int i = 0; i < nRows; ++i)
        {
            for (int j = 0; j < nColumns; ++j)
            {
                std::cout << result[i * nColumns + j] << " ";
            }
            std::cout << std::endl;
        }
    }

    double *filteredResult;

    // Group by recTrackId
    std::map<int, std::vector<Hit>> hitsOnTrackMap;
    std::map<int, Hit> maxBetaHitMap;
    std::map<int, Track> trackMap;

    // loop over results to create hits
    for (int i = 0; i < nRows; ++i)
    {
        int idx = i * nColumns;
        double beta = result[idx + 9]; // beta is the last column

        // Create hit from result
        Hit hit;
        int recTrackId = static_cast<int>(result[idx + 0]);
        hit.recTrackId = recTrackId;
        hit.gid = static_cast<int>(result[idx + 1]);
        hit.beta = result[idx + 2];
        hit.centerX = result[idx + 3];
        hit.centerY = result[idx + 4];
        hit.centerZ = result[idx + 5];
        hit.momX = result[idx + 6];
        hit.momY = result[idx + 7];
        hit.momZ = result[idx + 8];
        hit.posX = result[idx + 9];
        hit.posY = result[idx + 10];
        hit.posZ = result[idx + 11];
        hit.charge = static_cast<int>(result[idx + 12]) > 0 ? 1 : -1; // charge is 1 or -1
        if (debug)
        {
            std::cout << "Hit recTrackId: " << recTrackId << " gid " << hit.gid
                      << " beta " << hit.beta
                      << " center(" << hit.centerX << ", " << hit.centerY << ", " << hit.centerZ << ")"
                      << " mom(" << hit.momX << ", " << hit.momY << ", " << hit.momZ << ")"
                      << " pos(" << hit.posX << ", " << hit.posY << ", " << hit.posZ << ")"
                      << " q " << hit.charge
                      << std::endl;
        }
        hitsOnTrackMap[recTrackId].push_back(hit);

        // put hit with max beta into maxBetaMap
        if (maxBetaHitMap.find(recTrackId) == maxBetaHitMap.end() || hit.beta > maxBetaHitMap[recTrackId].beta)
        {
            maxBetaHitMap[recTrackId] = hit;
        }
    }

    // loop over maxBetaMap to find the max beta hit and create tracks
    for (const auto &pair : maxBetaHitMap)
    {
        int recTrackId = pair.first;
        Hit hit = pair.second;

        if (debug)
        {
            std::cout << "Max beta hit for recTrackId: " << recTrackId
                      << " gid " << hit.gid
                      << " beta " << hit.beta
                      << " center(" << hit.centerX << ", " << hit.centerY << ", " << hit.centerZ << ")"
                      << " mom(" << hit.momX << ", " << hit.momY << ", " << hit.momZ << ")"
                      << " pos(" << hit.posX << ", " << hit.posY << ", " << hit.posZ << ")"
                      << std::endl;
        }

        // Store the track
        Track track;
        track.recTrackId = recTrackId;
        track.centerX = hit.centerX;
        track.centerY = hit.centerY;
        track.centerZ = hit.centerZ;
        track.momX = hit.momX;
        track.momY = hit.momY;
        track.momZ = hit.momZ;
        track.posX = hit.posX;
        track.posY = hit.posY;
        track.posZ = hit.posZ;
        track.charge = hit.charge;
        // track.nHits = 0;
        trackMap.insert({recTrackId, track});
        if (debug)
        {
            std::cout << "Track recTrackId: " << recTrackId
                      << " center(" << track.centerX << "," << track.centerY << "," << track.centerZ << ")"
                      << " mom(" << track.momX << "," << track.momY << "," << track.momZ << ")"
                      << " pos(" << track.posX << "," << track.posY << "," << track.posZ << ")"
                      << " q " << track.charge
                      << std::endl;
        }
    } // end of loop over trackMap

    // Loop over Track map to put hits into their tracks
    int nHitOnTrack = 0;
    for (const auto &pair : trackMap)
    {
        int recTrackId = pair.first;
        Hits &hits = hitsOnTrackMap[recTrackId];
        Track &track = trackMap[recTrackId];

        for (const auto &hit : hits)
        {
            double distance = sqrt(
                (track.centerX - hit.centerX) * (track.centerX - hit.centerX) +
                (track.centerY - hit.centerY) * (track.centerY - hit.centerY) +
                (track.centerZ - hit.centerZ) * (track.centerZ - hit.centerZ));

            if (debug)
            {
                std::cout << "Track center " << track.centerX << ", " << track.centerY << ", " << track.centerZ << " "
                          << " Hit center: " << hit.centerX << ", " << hit.centerY << ", " << hit.centerZ
                          << " recTrackId: " << recTrackId
                          << " Hit GID: " << hit.gid
                          << " Beta: " << hit.beta
                          << std::endl;
                std::cout << "Distance: " << distance << " distanceThreshold " << distanceThreshold << std::endl;
            }
            if (distance > distanceThreshold)
            {
                if (debug)
                {
                    Identifier id(hit.gid);
                    std::cout << "Skip hit "
                              << "(" << MdcID::layer(id)
                              << "," << MdcID::wire(id)
                              << ")due to distance" << std::endl;
                }
                continue; // Skip hits that are too far from the max beta hit
            }
            else
            {
                if (debug)
                {
                    std::cout << "Hit with recTrackId: " << recTrackId << " added to track." << std::endl;
                }
            }

            // Add hit to the track
            track.hits.push_back(hit);

            if (debug)
            {
                Identifier id(hit.gid);
                std::cout << "Adding hit to track recTrackId: " << recTrackId << ", Hit " << hit.gid
                          << "(" << MdcID::layer(id)
                          << "," << MdcID::wire(id)
                          << ")" << std::endl;
            }
        } // end loop over hits
        track.nHits = track.hits.size(); // Update the number of hits in the track
        nHitOnTrack += track.nHits;

        /// Store the track
        storeTrack(track);
    } // end loop over track

    if (debug)
    {
        std::cout << "MLTrackingAlg::inference() stored " << trackMap.size() << " tracks."
                  << " pred time " << timer[1]->elapsed() << std::endl;
        for (const auto &pair : trackMap)
        {
            const Track &track = pair.second;
            std::cout << "run " << eventHeader->runNumber() << " evt " << eventHeader->eventNumber()
                      << " Track " << track.recTrackId
                      << " nDigi " << nDigi << " nTruthHitOnTrack " << nDigiOnTrack
                      << " nPredHitOnTrack " << track.nHits
                      << " mom(" << track.momX << ", " << track.momY << ", " << track.momZ << ")"
                      << " pos(" << track.posX << ", " << track.posY << ", " << track.posZ << ")"
                      << " q " << track.charge << std::endl;
            for (const auto &hit : track.hits)
            {
                std::cout << "  Hit GID: " << hit.gid << ", Beta: " << hit.beta
                          << " mom(" << hit.momX
                          << "," << hit.momY
                          << ", " << hit.momZ
                          << ") pos(" << hit.posX
                          << "," << hit.posY
                          << "," << hit.posZ
                          << ") q " << hit.charge
                          << std::endl;
            }
        }
    }

    // release Python object
    Py_XDECREF(arguments);
    Py_XDECREF(nodeFeatures.data());
    Py_XDECREF(results);
} // end of inference