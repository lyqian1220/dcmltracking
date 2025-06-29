#[============================================[
        Add Python and NumPy dependencies
]============================================]
find_package(Python COMPONENTS Development REQUIRED)
# NumPy path
include_directories(${MLTRACKINGEVNROOT}/site-packages/numpy/core/include)

include_directories(${Python_INCLUDE_DIRS} ${NumPy_INCLUDE_DIRS})
#[============================================[
          Specify the Python library
]============================================]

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
