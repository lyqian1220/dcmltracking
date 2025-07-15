#[============================================[
        Add Python and NumPy dependencies
]============================================]
find_package(Python COMPONENTS Development REQUIRED)

#find_package(onnxruntime REQUIRED PATHS /scratchfs/bes/zhangyao/ML/onnx/onnxruntime-linux-x64-1.22.0/include)

execute_process(
    COMMAND /hpcfs/bes/mlgpu/miaofeng/GNN/gnn_venv_py311/bin/python3 -c "import numpy; print(numpy.get_include())"
    OUTPUT_VARIABLE NumPy_INCLUDE_DIR
    OUTPUT_STRIP_TRAILING_WHITESPACE
)

include_directories(${Python_INCLUDE_DIRS} ${NumPy_INCLUDE_DIRS})

boss_add_module(MLTrackingAlg
    SOURCES
        src/MLTrackingAlgBase.cxx
        src/MLTrackingAlg.cxx
        src/MLTrackReader.cxx
        src/cpp_infer_demo.cxx
        #src/onnx/custom_ops.cc
        #src/onnx/example.cc
    LINK
        BesTimerSvcLib
        EventModel
        Gaudi::GaudiKernel
        McTruth
        MdcCalibFunSvcLib
        MdcGeomSvcLib
        MdcRecEvent
        MdcTrackHelper
        RawEvent
        RawDataProviderSvcLib
        RawEvent
        ReconEvent
        VertexFit
        ${Python_LIBRARIES}
)

add_executable(cpp_infer_demo src/cpp_infer_demo.cxx)
target_link_libraries(cpp_infer_demo ${Python_LIBRARIES})

install(TARGETS cpp_infer_demo
    DESTINATION bin
)

### Set ONNXRuntime paths
#set(CMAKE_CXX_STANDARD 17)
#list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
#
#find_package(ONNXRuntime REQUIRED)
#
#include_directories(${ONNXRUNTIME_INCLUDE_DIRS})
#add_executable(onnxruntime_example src/onnx/example.cc)
#target_link_libraries(onnxruntime_example ${ONNXRUNTIME_LIBRARIES})
#message(STATUS "ONNXRuntime include directories: ${ONNXRUNTIME_INCLUDE_DIRS}")
#message(STATUS "ONNXRuntime libraries: ${ONNXRUNTIME_LIBRARIES}")
#
#install(TARGETS onnxruntime_example
#    DESTINATION bin
#)
