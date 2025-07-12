cmake_minimum_required(VERSION 3.20)

project(BOSS_Gen LANGUAGES CXX Fortran C)

option(BOSS_EXPORT_BASE_RUNTIME_ENVVAR "Whether to export the base runtime environment variables" ON)

find_package(BOSS REQUIRED)
find_package(BOSS_Gen)

#[==============================================[
              Add subdirectories
]==============================================]
add_subdirectory(SingleParticleGun)
add_subdirectory(MultiParticleGun)

## Add TempPackage if it exists
#if(EXISTS ${PROJECT_SOURCE_DIR}/TempPackage/CMakeLists.txt)
#  message(STATUS "Found TempPackage, adding it...")
#  add_subdirectory(TempPackage)
#endif()
#
#install(
#  EXPORT ${PROJECT_NAME}
#  FILE ${PROJECT_NAME}Targets.cmake
#  DESTINATION "${GAUDI_INSTALL_CONFIGDIR}"
#)
#
#gaudi_install(CMAKE cmake/${PROJECT_NAME}Config.cmake)
