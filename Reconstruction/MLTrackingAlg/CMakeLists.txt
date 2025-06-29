#[============================================[
        Add Python and NumPy dependencies
]============================================]
find_package(Python COMPONENTS Development REQUIRED)
# NumPy path
include_directories(/hpcfs/bes/mlgpu/miaofeng/GNN/gnn_venv_py311/lib/python3.11/site-packages/numpy/core/include)

include_directories(${Python_INCLUDE_DIRS} ${NumPy_INCLUDE_DIRS})
#[============================================[
          Specify the Python library
]============================================]

#target_link_libraries(MLTrackingAlg PRIVATE ${Python_LIBRARIES})


boss_add_module(MLTrackingAlg
    SOURCES
        src/MLTrackingAlgBase.cxx
        src/MLTrackingAlg.cxx
        src/MLTrackReader.cxx
    LINK
        EventModel
        Gaudi::GaudiKernel
        McTruth
        MdcCalibFunSvcLib
        MdcGeomSvcLib
        MdcRecEvent
        RawEvent
        RawDataProviderSvcLib
        RawEvent
        ReconEvent
	VertexFit
        ${Python_LIBRARIES}
)
