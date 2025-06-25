# 设置 CMake 最低版本要求
cmake_minimum_required(VERSION 3.10)

# 定义项目名称
project(Genfit4ML)

# 设置 C++ 标准
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED True)


# 将自定义的 FindGenfit.cmake 所在目录添加到模块搜索路径
list(APPEND CMAKE_MODULE_PATH "${CMAKE_SOURCE_DIR}/cmake/Modules")

# find_package
FIND_PACKAGE(ROOT REQUIRED COMPONENTS Geom)
find_package(Genfit REQUIRED)
IF(ROOT_VERSION VERSION_LESS 6.20.0)
    MESSAGE(FATAL_ERROR "GenFit requires a ROOT version > 6.20.00")
ENDIF()

# 包含 GenFit 头文件目录
include_directories(${GenFit_INCLUDE_DIRS} ${ROOT_INCLUDE_DIRS})

# 公共代码库
add_library(common STATIC src/BESIIIField.cpp src/Genfit4MLUtil.cpp)

# 定义默认项目路径宏
target_compile_definitions(common PRIVATE
    DEFAULT_PROJECT_DIR=\"${CMAKE_SOURCE_DIR}\"
)

# 链接到可执行文件FitTrack
add_executable(FitTrack src/FitTrack.cpp)
target_link_libraries(FitTrack PRIVATE common ${GenFit_LIBRARIES} ${ROOT_LIBRARIES})

# 链接到可执行文件FitTrack4ML
add_executable(FitTrack4ML src/FitTrack4ML.cpp)
target_link_libraries(FitTrack4ML PRIVATE common ${GenFit_LIBRARIES} ${ROOT_LIBRARIES})

# 链接到可执行文件Extrapolate2Wires
add_executable(Extrapolate2Wires src/Extrapolate2Wires.cpp)
target_link_libraries(Extrapolate2Wires PRIVATE common ${GenFit_LIBRARIES} ${ROOT_LIBRARIES})
