cmake_minimum_required(VERSION 3.20)

project(BES3User LANGUAGES CXX C Fortran)

#[============================================[
        Find BOSS and check the version
]============================================]
find_package(BOSS REQUIRED)


#[============================================[
     Replace 8.x.x with the actual version
]============================================]
set(TARGET_BOSS_VERSION "8.0.0-pre2")

if(NOT BOSS_VERSION STREQUAL ${TARGET_BOSS_VERSION})
  message(FATAL_ERROR "BOSS version mismatch: expected ${TARGET_BOSS_VERSION}, found ${BOSS_VERSION}")
else()
  message(STATUS "Found BOSS: ${BOSS_VERSION}")
endif()

#[============================================[
            Add your packages here
]============================================]
add_subdirectory(Generator)
add_subdirectory(Reconstruction)
add_subdirectory(Simulation)
add_subdirectory(Mdc)
add_subdirectory(Utilities)
