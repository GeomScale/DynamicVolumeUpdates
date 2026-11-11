# relvol: relative volume of a halfspace cut of an H-polytope (multilevel splitting, the hybrid, and baselines).
# Header-only use of volesti (git submodule ../volesti, pinned at af0e2aa3, the commit every result was produced with).
#
#   cmake -S relvol -B build && cmake --build build -j2        # build/relvol, build/fva
#
# Options:
#   -DVOLESTI_DIR=<path>        volesti source tree (default: the submodule)
#   -DRELVOL_OVERRIDE=<path>    directory searched before volesti/include, to build a variant with patched headers:
#                               relvol/overrides/crhmc_fixed_weights (B27 test), relvol/overrides/abw_fix (ABW fix)
#   -DRELVOL_NATIVE=OFF         no -march=native (the published timings use -march=native)
cmake_minimum_required(VERSION 3.14)
project(relvol C CXX)

set(VOLESTI_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../volesti" CACHE PATH "volesti source tree")
set(RELVOL_OVERRIDE "" CACHE PATH "directory with replacement volesti headers, searched first")
option(RELVOL_NATIVE "compile with -march=native" ON)

if(NOT EXISTS "${VOLESTI_DIR}/include/volume/volume_cooling_balls.hpp")
  message(FATAL_ERROR "volesti not found at ${VOLESTI_DIR}: run 'git submodule update --init volesti'")
endif()
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_EXTENSIONS ON)   # gnu++17, as volesti's own builds

set(VC "${VOLESTI_DIR}/external/cmake-files")

# Eigen and Boost: the system copies if present, otherwise volesti's downloaders.
find_package(Eigen3 3.3 QUIET NO_MODULE)
if(Eigen3_FOUND)
  set(RELVOL_EIGEN Eigen3::Eigen)
else()
  include("${VC}/Eigen.cmake")
  GetEigen()
endif()
if(POLICY CMP0167)
  cmake_policy(SET CMP0167 NEW)
endif()
find_package(Boost 1.66 QUIET CONFIG)
if(Boost_FOUND)
  include_directories(${Boost_INCLUDE_DIRS})
else()
  include("${VC}/Boost.cmake")
  GetBoost()
endif()
include("${VC}/LPSolve.cmake")   # target lp_solve (lp_solve 5.5.2.11, downloaded once into volesti/external/_deps)
GetLPSolve()
include("${VC}/Spectra.cmake")
GetSpectra()
include("${VC}/QD.cmake")        # target QD_LIB (double-double arithmetic, used by the CRHMC presolve)
GetQD()

set(RELVOL_DEFS SIMD_LEN=0 EIGEN_NO_DEBUG BOOST_NO_AUTO_PTR DISABLE_NLP_ORACLES)

add_executable(relvol relvol.cpp)
if(RELVOL_OVERRIDE)
  get_filename_component(RELVOL_OVERRIDE_ABS "${RELVOL_OVERRIDE}" ABSOLUTE BASE_DIR "${CMAKE_SOURCE_DIR}/..")
  target_include_directories(relvol BEFORE PRIVATE "${RELVOL_OVERRIDE_ABS}")
  message(STATUS "relvol: headers in ${RELVOL_OVERRIDE_ABS} override volesti's")
endif()
target_include_directories(relvol PRIVATE "${VOLESTI_DIR}/include" "${VOLESTI_DIR}/external"
                                          "${VOLESTI_DIR}/external/PackedCSparse/qd")
target_compile_definitions(relvol PRIVATE ${RELVOL_DEFS})
target_link_libraries(relvol PRIVATE lp_solve QD_LIB ${RELVOL_EIGEN} ${CMAKE_DL_LIBS})

add_executable(fva fva.cpp)        # flux variability analysis of a .sf model (writes the .fva file of data/)
target_link_libraries(fva PRIVATE lp_solve ${CMAKE_DL_LIBS})

if(RELVOL_NATIVE)
  target_compile_options(relvol PRIVATE -march=native)
endif()
