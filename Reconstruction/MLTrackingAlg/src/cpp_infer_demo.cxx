// single event inference demo#define NPY_NO_DEPRECATED_API NPY_1_7_API_VERSION
#define NPY_NO_DEPRECATED_API NPY_1_7_API_VERSION
#include <Python.h>
#include <numpy/arrayobject.h>
#include <iostream>
#include <vector>

int main()
{

    Py_Initialize();

    std::string pythonEnvPath = "/path/to/your/python/env"; //FIXME before use
    std::string modelSrcPath = "/path/to/your/model/src"; //FIXME before use

    std::string pythonCode = "import os; import sys; "
                         "site_packages = '" + pythonEnvPath + "'; "
                         "sys.path = [site_packages] + sys.path; "
                         "sys.path.insert(0,'" + modelSrcPath + "');";
    PyRun_SimpleString(pythonCode.c_str());
    PyRun_SimpleString("print('sys.path:', sys.path)");

    import_array();

    PyObject *pModule = PyImport_ImportModule("cpp_infer_api");
    if (!pModule)
    {
        PyErr_Print();
        std::cerr << "Cannot import module cpp_infer_api\n";
        return 1;
    }

    PyObject *pFunc = PyObject_GetAttrString(pModule, "run_direct_inference");
    if (!pFunc || !PyCallable_Check(pFunc))
    {
        PyErr_Print();
        std::cerr << "Cannot find function run_direct_inference\n";
        Py_DECREF(pModule);
        return 1;
    }

    // 假设有2个节点，每个节点6个特征
    // std::vector<float> node_features = {
    //     0.1f, 0.2f, 0.3f, 0.4f, 0.5f, 0.6f, 0.1f,  // 节点1
    //     0.7f, 0.8f, 0.9f, 1.0f, 1.1f, 1.2f, 0.2f    // 节点2
    // };
    std::vector<float> node_features = {
        -0.0730403f, -0.0205995f, 0.208718f, 0.512311f, 0.181818f, 0.0f, 0.0f,
        -0.0833853f, -0.0277533f, 0.264558f, 0.387073f, 0.363636f, 0.0232558f, 0.25f,
        -0.0975941f, -0.0227558f, 0.408709f, 0.636167f, 0.545455f, 0.0465116f, 0.5f,
        -0.109453f, -0.0282336f, 0.120096f, 0.430303f, 0.727273f, 0.0697674f, 0.75f,
        -0.122282f, -0.021218f, 0.097882f, 0.356694f, 0.909091f, 0.0930233f, 0.0f,
        -0.133469f, -0.0265487f, 0.257357f, 0.184099f, 1.09091f, 0.116279f, 0.25f,
        -0.146369f, -0.0202453f, 0.319613f, 0.210931f, 1.27273f, 0.139535f, 0.5f,
        -0.194944f, -0.028388f, 0.463416f, 0.229148f, 1.72727f, 0.186047f, 0.0f,
        -0.209328f, -0.0393778f, 0.237603f, 0.0983032f, 1.90909f, 0.209302f, 0.25f,
        -0.225015f, -0.0454008f, 0.53496f, 0.267719f, 2.09091f, 0.232558f, 0.5f,
        -0.227681f, -0.0292327f, 0.542053f, 0.267719f, 2.09091f, 0.232558f, 0.5f,
        -0.242279f, -0.0399432f, 0.176682f, 0.107626f, 2.27273f, 0.255814f, 0.75f,
        -0.258023f, -0.0463327f, 0.523313f, 0.257625f, 2.45455f, 0.27907f, 0.0f,
        -0.27523f, -0.0405442f, 0.176942f, 0.0937427f, 2.63636f, 0.302326f, 0.25f,
        -0.290847f, -0.0471888f, 0.566859f, 0.241279f, 2.81818f, 0.325581f, 0.5f,
        -0.293035f, -0.0308066f, 0.547381f, 0.241279f, 2.81818f, 0.325581f, 0.5f,
        -0.307865f, -0.0411249f, 0.221246f, 0.0680867f, 3.0f, 0.348837f, 0.75f,
        -0.324442f, -0.0400161f, 0.227866f, 0.0578261f, 3.18182f, 0.372093f, 0.0f,
        -0.341f, -0.0335856f, 0.289136f, 0.0553131f, 3.36364f, 0.395349f, 0.25f,
        -0.356494f, -0.0401673f, 0.291375f, 0.0556141f, 3.54545f, 0.418605f, 0.5f,
        -0.373042f, -0.0335744f, 0.174349f, 0.0834902f, 3.72727f, 0.44186f, 0.75f,
        -0.395068f, -0.0389108f, 0.297469f, 0.0667711f, 4.0f, 0.465116f, 0.0f,
        -0.409464f, -0.0484633f, 0.439143f, 0.162831f, 4.18182f, 0.488372f, 0.25f,
        -0.426149f, -0.041972f, 0.138274f, 0.135432f, 4.36364f, 0.511628f, 0.5f,
        -0.443127f, -0.0348749f, 0.351122f, 0.0678143f, 4.54545f, 0.534884f, 0.75f,
        -0.460864f, -0.0123426f, 0.135238f, 0.132662f, 4.72727f, 0.55814f, 0.0f,
        -0.476952f, -0.0042569f, 0.283695f, 0.0648993f, 4.90909f, 0.581395f, 0.25f,
        -0.493333f, -0.0132121f, 0.574645f, 0.247561f, 5.09091f, 0.604651f, 0.5f,
        -0.49349f, 0.0044045f, 0.539157f, 0.247561f, 5.09091f, 0.604651f, 0.5f,
        -0.510226f, -0.00455388f, 0.348893f, 0.0712308f, 5.27273f, 0.627907f, 0.75f,
        -0.526215f, -0.0278434f, 0.08221f, 0.220345f, 5.45455f, 0.651163f, 0.0f,
        -0.542064f, -0.0204778f, 0.341015f, 0.0762638f, 5.63636f, 0.674419f, 0.25f,
        -0.557767f, -0.0295129f, 0.476477f, 0.20759f, 5.81818f, 0.697674f, 0.5f,
        -0.574432f, -0.0217006f, 0.225938f, 0.097182f, 6.0f, 0.72093f, 0.75f,
        -0.590756f, 0.0193393f, 0.374051f, 0.097422f, 6.18182f, 0.744186f, 0.0f,
        -0.605542f, 0.0277623f, 0.219005f, 0.0855429f, 6.36364f, 0.767442f, 0.25f,
        -0.620703f, 0.0366048f, 0.106801f, 0.189677f, 6.54545f, 0.790698f, 0.5f,
        -0.63603f, 0.0458702f, 0.267412f, 0.0909155f, 6.72727f, 0.813953f, 0.75f,
        -0.665816f, 0.036205f, 0.446774f, 0.163259f, 7.0f, 0.837209f, 0.0f,
        -0.682246f, 0.0287064f, 0.436953f, 0.137658f, 7.18182f, 0.860465f, 0.25f,
        -0.698119f, 0.0379615f, 0.277605f, 0.0694642f, 7.36364f, 0.883721f, 0.5f,
        -0.714114f, 0.047627f, 0.137787f, 0.148392f, 7.54545f, 0.906977f, 0.75f,
        -0.730272f, 0.051706f, 0.268704f, 0.0885416f, 7.72727f, 0.930233f, 0.0f,
        -0.745113f, 0.0609321f, 0.149135f, 0.144559f, 7.90909f, 0.953488f, 0.25f,
        -0.760186f, 0.0705203f, 0.147483f, 0.189608f, 8.09091f, 0.976744f, 0.5f};
    std::vector<int> gids = {
        23, 66, 111, 164, 219, 288, 363, 523, 600, 682, 681, 770, 864, 964, 1070, 1069, 1182, 1302, 1430, 1564, 1704, 1857, 2018, 2177, 2337, 2497, 2673, 2849, 2848, 3025, 3225, 3433, 3641, 3849, 4062, 4302, 4541, 47, 81, 5033, 5290, 5545, 5801, 6072, 6360, 6647};
    int nFeatures = 7; // 每个节点7个特征
    int nDigi = node_features.size() / nFeatures;
    npy_intp feat_dims[] = {nDigi, nFeatures}; // 2个节点，每个7维
    PyObject *py_feat = PyArray_SimpleNewFromData(2, feat_dims, NPY_FLOAT, node_features.data());

    npy_intp dims[1] = {nDigi};
    PyObject *gidsForArgument = PyArray_SimpleNewFromData(1, dims, NPY_INT, gids.data());

    // // edge_index shape: [2, E]，比如一条边 0->1
    // std::vector<long> edge_index = {0, 1};
    // npy_intp edge_dims[] = {2, 1}; // 1条边
    // PyObject *py_edges = PyArray_SimpleNewFromData(2, edge_dims, NPY_LONG, edge_index.data());

    // // batch shape: [N]，每个节点属于哪个图，这里都属于同一个图
    // std::vector<long> batch = {0, 0};
    // npy_intp batch_dims[] = {nDigi};
    // PyObject *py_batch = PyArray_SimpleNewFromData(1, batch_dims, NPY_LONG, batch.data());

    // 组装参数
    PyObject *pArgs = PyTuple_New(3);
    PyTuple_SetItem(pArgs, 0, PyUnicode_FromString("/scratchfs/bes/zhangyao/ML/dcmltracking/Reconstruction/MLTrackingAlg/share/")); // config file path PyTuple_SetItem(pArgs, 1, py_feat);
    PyTuple_SetItem(pArgs, 1, py_feat);
    PyTuple_SetItem(pArgs, 2, gidsForArgument);

    PyObject *pResult = PyObject_CallObject(pFunc, pArgs);

    if (pResult && PyArray_Check(pResult))
    {
        PyArrayObject *arr = (PyArrayObject *)pResult;
        float *result = (float *)PyArray_DATA(arr);
        npy_intp size = PyArray_SIZE(arr);
        std::cout << "推理结果: ";
        for (npy_intp i = 0; i < size; i++)
        {
            std::cout << result[i] << " ";
        }
        std::cout << std::endl;
    }
    else
    {
        PyErr_Print();
        std::cerr << "推理失败或返回结果无效\n";
    }

    Py_XDECREF(pResult);
    Py_XDECREF(pArgs);
    Py_XDECREF(pFunc);
    Py_XDECREF(pModule);

    Py_Finalize();
    return 0;
}
