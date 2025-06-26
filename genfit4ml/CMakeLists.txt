project(Genfit4ML)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED True)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_SOURCE_DIR}/cmake/Modules")

# Find_package
FIND_PACKAGE(ROOT REQUIRED COMPONENTS Geom)
find_package(Genfit REQUIRED)
IF(ROOT_VERSION VERSION_LESS 6.20.0)
    MESSAGE(FATAL_ERROR "GenFit requires a ROOT version > 6.20.00")
ENDIF()

# Includ GenFit headers
include_directories(${GenFit_INCLUDE_DIRS} ${ROOT_INCLUDE_DIRS})

# Define public sources
add_library(common STATIC src/GenfitField.cpp src/Genfit4MLUtil.cpp src/BESIIIField.cpp)

# Define comonn
target_compile_definitions(common PRIVATE
    DEFAULT_PROJECT_DIR=\"${CMAKE_SOURCE_DIR}\"
)

# Link to execuale
add_executable(FitTrack src/FitTrack.cpp)
target_link_libraries(FitTrack PRIVATE common ${GenFit_LIBRARIES} ${ROOT_LIBRARIES})

# Link to execuale
add_executable(FitTrack4ML src/FitTrack4ML.cpp)
target_link_libraries(FitTrack4ML PRIVATE common ${GenFit_LIBRARIES} ${ROOT_LIBRARIES})
