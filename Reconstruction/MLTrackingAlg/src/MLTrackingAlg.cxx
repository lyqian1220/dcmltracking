////---------------------------------------------------------------------------//
////Description: Read machine learning output to do fit
////Author: Liyan Qian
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

#include "TVector3.h"

#include <fstream>

DECLARE_COMPONENT(MLTrackingAlg)

MLTrackingAlg::MLTrackingAlg(const std::string &name, ISvcLocator *pSvcLocator) : MLTrackingAlgBase(name, pSvcLocator)
{
    declareProperty("debug", m_debug = false);
}

MLTrackingAlg::~MLTrackingAlg()
{
    Py_XDECREF(m_pModule);
    Py_XDECREF(m_pFunc);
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
    if( m_debug ){
        std::cout<<"run "<<m_eventHeader->runNumber()<<" event "<<m_eventHeader->eventNumber()<<std::endl;
    }

    // TODO get MdcDigi and call ML tracking model to do the inference and get tracks and hits
    Tracks tracks;
    Hits inputHits;

    inference(tracks, inputHits);
    std::cout<<__LINE__<<std::endl;

    return StatusCode::SUCCESS;
}

bool MLTrackingAlg::initializeModel(){

    Py_Initialize();

    /// site-packages
    PyRun_SimpleString("import sys");
    PyRun_SimpleString("sys.path = ['/hpcfs/bes/mlgpu/miaofeng/GNN/gnn_venv_py311/lib/python3.11/site-packages', '/hpcfs/bes/mlgpu/miaofeng/GNN/besgnn/src'] + sys.path");
    PyRun_SimpleString("import sys; print('sys.path:', sys.path)");

    import_array();
    if (PyErr_Occurred()) {
        PyErr_Print();
        std::cerr << "numpy.core.multiarray failed to import\n";
        return false;
    }

    /// import model and function
    m_pModule = PyImport_ImportModule("cat_finder.cpp_infer_api");
    if (!m_pModule) {
        PyErr_Print();
        std::cerr << "Cannot import module cat_finder.cpp_infer_api\n";
        return false;
    }

    m_pFunc = PyObject_GetAttrString(m_pModule, "run_direct_inference");
    if (!m_pFunc || !PyCallable_Check(m_pFunc)) {
        PyErr_Print();
        std::cerr << "Cannot find function run_direct_inference\n";
        Py_DECREF(m_pModule);
        return false;
    }
    return true;
}

void MLTrackingAlg::inference(Tracks tracks, Hits hits)
{
    double t0=0.;
    SmartDataPtr<RecEsTimeCol> recEsTimeCol(eventSvc(),"/Event/Recon/RecEsTimeCol");
    if(recEsTimeCol){
        if(0!=recEsTimeCol->size()){
            RecEsTimeCol::iterator itRecEsTimeCol=recEsTimeCol->begin();
            if(recEsTimeCol->end()!=itRecEsTimeCol){
                t0=(*itRecEsTimeCol)->getTest();
            }    
        }    
    }
    int nDigi = 0;
    MdcDigiVec mdcDigiVec=m_rawDataProviderSvc->getMdcDigiVec();
    MdcDigiVec::iterator iter=mdcDigiVec.begin();
    std::vector<float> node_features;
    for(;iter!=mdcDigiVec.end();iter++ ) {
        //MdcDigi* mdcDigi=iter->second;
        MdcDigi* mdcDigi=(*iter);
        unsigned layer=MdcID::layer(mdcDigi->identify());
        unsigned cell=MdcID::wire(mdcDigi->identify());
        int slayer = m_mdcGeomSvc->Wire(layer, cell)->Lyr()->SLayer();
        int clayer = layer % 4;
        int gid = m_mdcGeomSvc->Wire(layer,cell)->Id();
        double T0Walk=m_mdcCalibFunSvc->getT0(layer,cell)
        +m_mdcCalibFunSvc->getTimeWalk(layer,mdcDigi->getChargeChannel());
        double rawDriftTime=RawDataUtil::MdcTime(mdcDigi->getTimeChannel())-t0-T0Walk;

        double rawDriftDist=m_mdcCalibFunSvc->driftTimeToDist(rawDriftTime,layer,cell,0,0)/10.;//mm to cm
        int lrCalib = 2;//lr unknown
        int adc = mdcDigi->getChargeChannel();
        double rawDriftDistErr=0.1 * m_mdcCalibFunSvc->getSigma(layer,lrCalib,rawDriftDist*10.,0,0,0.*10.,adc); //Calib special resolution mm -> cm

        HepPoint3D eastP = m_mdcGeomSvc->Wire(layer,cell)->Backward()/10.;//east,to cm
        HepPoint3D westP = m_mdcGeomSvc->Wire(layer,cell)->Forward()/10.;//west,to cm
        TVector3 end0(eastP.x(),eastP.y(),eastP.z());
        TVector3 end1(westP.x(),westP.y(),westP.z());
        float middle_x = (end0.x()+end1.x())/2.;
        float middle_y = (end0.y()+end1.y())/2.;
        //node_features->push_back(middle_x,middle_y,rawDriftDist,rawDriftDistErr,slayer,layer,clayer);
        node_features.push_back(middle_x);
        node_features.push_back(middle_y);
        node_features.push_back(rawDriftDist);
        node_features.push_back(slayer);
        node_features.push_back(layer);
        node_features.push_back(clayer);
        nDigi++;
    }

    // 假设 nDigi 已经等于 mdcDigiVec.size()
    npy_intp feat_dims[] = {nDigi, 6};
    PyObject* py_feat = PyArray_SimpleNewFromData(2, feat_dims, NPY_FLOAT, node_features.data());

    // edge_index: [2, E]，这里举例每个节点和下一个节点连边（虚拟例子）
    std::vector<long> edge_index;
    for (int i = 0; i < nDigi - 1; ++i) {
        edge_index.push_back(i);     // from
        edge_index.push_back(i + 1); // to
    }
    npy_intp edge_dims[] = {2, nDigi - 1};
    PyObject* py_edges = PyArray_SimpleNewFromData(2, edge_dims, NPY_LONG, edge_index.data());

    // batch: [nDigi]，全 0
    std::vector<long> batch(nDigi, 0);
    npy_intp batch_dims[] = {nDigi};
    PyObject* py_batch = PyArray_SimpleNewFromData(1, batch_dims, NPY_LONG, batch.data());

    PyObject* pArgs = PyTuple_New(4);
    PyTuple_SetItem(pArgs, 0, PyUnicode_FromString("/hpcfs/bes/mlgpu/miaofeng/GNN/besgnn/results_0530/run_1/"));
    PyTuple_SetItem(pArgs, 1, py_feat);
    PyTuple_SetItem(pArgs, 2, py_edges);
    PyTuple_SetItem(pArgs, 3, py_batch);

    PyObject* pResult = PyObject_CallObject(m_pFunc, pArgs);

    if (pResult && PyArray_Check(pResult)) {
        PyArrayObject* arr = (PyArrayObject*)pResult;
        float* result = (float*)PyArray_DATA(arr);
        npy_intp size = PyArray_SIZE(arr);
        std::cout << "推理结果: ";
        for (npy_intp i = 0; i < size; i++) {
            std::cout << result[i] << " ";
        }
        std::cout << std::endl;
    } else {
        PyErr_Print();
        std::cerr << "There is an error during inference\n";
    }

    // Clear
    Py_XDECREF(pResult);
    Py_XDECREF(pArgs);
}

void MLTrackingAlg::storeTrack(Tracks tracks, Hits hits)
{

    // Loop over the tracks in the current event
    for (auto &track : tracks)
    {

        if (m_debug)
        {
            std::cout << "Track " << track.recTrackId << std::endl;
        }

        RecMdcTrack *recMdcTrack = new RecMdcTrack();

        // Convert Track to RecMdcTrack
        convertToRecMdcTrack(track, *recMdcTrack);

        // Store hits to RecMdcHitCol
        HitRefVec hitRefVec;

        Hits hits; // TODO

        storeHits(track.recTrackId, hits, hitRefVec);
        recMdcTrack->setVecHits(hitRefVec);
        m_recMdcTrackCol->push_back(recMdcTrack);
    }

} // end of storeTrack

void MLTrackingAlg::storeHits(int currentTrackId, Hits hits, HitRefVec &hitRefVec)
{

    // TODO found the hits for the current trackId ...
    for (const Hit &hit : hits)
    {
        RecMdcHit *recMdcHit = new RecMdcHit();

        // Convert Hit to RecMdcHit
        convertToRecMdcHit(hit, *recMdcHit);
        m_recMdcHitCol->push_back(recMdcHit);
        hitRefVec.push_back(SmartRef<RecMdcHit>(recMdcHit));
    }
} // end of storeHits
