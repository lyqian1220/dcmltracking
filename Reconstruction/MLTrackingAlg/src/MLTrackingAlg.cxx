////---------------------------------------------------------------------------//
////Description: Read machine learning output to do fit
////Author: Liyan Qian
////Created: 4.28.2025
////Modified:
////Comment:
//
#include "MLTrackingAlg.h"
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
#include "MdcGeomSvc/IMdcGeomSvc.h"
#include "VertexFit/Helix.h"

#include "TVector3.h"

#include <fstream>

DECLARE_COMPONENT(MLTrackingAlg)

MLTrackingAlg::MLTrackingAlg(const std::string &name, ISvcLocator *pSvcLocator) : MLTrackingAlgBase(name, pSvcLocator)
{
    declareProperty("debug", m_debug = false);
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

    //TODO, init env, load model
    //initializeModel();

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

    // TODO get MdcDigi and call ML tracking model to do the inference and get tracks and hits
    std::vector<Hit*> inputHits;
    std::vector<Track*> tracks;

    //inference(inputHits, tracks);

    return StatusCode::SUCCESS;
}

//void MLTrackingAlg::initializeModel(){
//
//    Py_Initialize();
//
//    // 只用虚拟环境的 site-packages
//    PyRun_SimpleString("import sys");
//    PyRun_SimpleString("sys.path = ['/hpcfs/bes/mlgpu/miaofeng/GNN/gnn_venv_py311/lib/python3.11/site-packages', '/hpcfs/bes/mlgpu/miaofeng/GNN/besgnn/src'] + sys.path");
//    PyRun_SimpleString("import sys; print('sys.path:', sys.path)");
//
//    import_array();
//
//    PyObject* pModule = PyImport_ImportModule("cat_finder.cpp_infer_api");
//    if (!pModule) {
//        PyErr_Print();
//        std::cerr << "Cannot import module cat_finder.cpp_infer_api\n";
//        return 1;
//    }
//
//    PyObject* pFunc = PyObject_GetAttrString(pModule, "run_direct_inference");
//    if (!pFunc || !PyCallable_Check(pFunc)) {
//        PyErr_Print();
//        std::cerr << "Cannot find function run_direct_inference\n";
//        Py_DECREF(pModule);
//        return 1;
//    }
//}
//
//void MLTrackingAlg::inference(std::vector<Hit*> hits, std::vector<Tracks*> &tracks){
//    //TODO convert digi/hits to node features
//
//    // 假设有2个节点，每个节点6个特征
//    std::vector<float> node_features = {
//        0.1f, 0.2f, 0.3f, 0.4f, 0.5f, 0.6f,   // 节点1
//        0.7f, 0.8f, 0.9f, 1.0f, 1.1f, 1.2f    // 节点2
//    };
//    npy_intp feat_dims[] = {2, 6}; // 2个节点，每个6维
//    PyObject* py_feat = PyArray_SimpleNewFromData(2, feat_dims, NPY_FLOAT, node_features.data());
//
//    // edge_index shape: [2, E]，比如一条边 0->1
//    std::vector<long> edge_index = {0, 1};
//    npy_intp edge_dims[] = {2, 1}; // 1条边
//    PyObject* py_edges = PyArray_SimpleNewFromData(2, edge_dims, NPY_LONG, edge_index.data());
//
//    // batch shape: [N]，每个节点属于哪个图，这里都属于同一个图
//    std::vector<long> batch = {0, 0};
//    npy_intp batch_dims[] = {2};
//    PyObject* py_batch = PyArray_SimpleNewFromData(1, batch_dims, NPY_LONG, batch.data());
//
//    // 组装参数
//    PyObject* pArgs = PyTuple_New(4);
//    PyTuple_SetItem(pArgs, 0, PyUnicode_FromString("/hpcfs/bes/mlgpu/miaofeng/GNN/besgnn/results_0530/run_1/"));
//    PyTuple_SetItem(pArgs, 1, py_feat);
//    PyTuple_SetItem(pArgs, 2, py_edges);
//    PyTuple_SetItem(pArgs, 3, py_batch);
//
//    PyObject* pResult = PyObject_CallObject(pFunc, pArgs);
//
//    if (pResult && PyArray_Check(pResult)) {
//        PyArrayObject* arr = (PyArrayObject*)pResult;
//        float* result = (float*)PyArray_DATA(arr);
//        npy_intp size = PyArray_SIZE(arr);
//        std::cout << "推理结果: ";
//        for (npy_intp i = 0; i < size; i++) {
//            std::cout << result[i] << " ";
//        }
//        std::cout << std::endl;
//    } else {
//        PyErr_Print();
//        std::cerr << "推理失败或返回结果无效\n";
//    }
//
//    Py_XDECREF(pResult);
//    Py_XDECREF(pArgs);
//    Py_XDECREF(pFunc);
//    Py_XDECREF(pModule);
//
//    //TODO,return track
//
//}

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
