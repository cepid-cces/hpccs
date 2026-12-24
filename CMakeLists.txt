#
#   HPCCS - High Performance Collision Cross Section Calculation
#   CMake build
#
#   cmake -B build                      # Release, GCC/Clang or Intel, whatever CXX points to
#   cmake --build build -j
#   ./build/hpccs file.pqr              # run from the repository root (reads config/)
#
#   Options:
#     -DHPCCS_LTO=ON         link-time optimization (-flto / -ipo); off by default, see README
#     -DHPCCS_NATIVE=OFF     do not use -march=native / -xHost (portable binary)
#     -DHPCCS_FAST_MATH=OFF  do not use -ffast-math / -fp-model fast (keeps -fno-math-errno)
#
cmake_minimum_required(VERSION 3.16)
project(HPCCS VERSION 1.0 LANGUAGES CXX)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
  set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS Debug Release RelWithDebInfo MinSizeRel)
endif()

option(HPCCS_LTO       "Enable link-time optimization"               OFF)
option(HPCCS_NATIVE    "Optimize for the build machine's CPU"         ON)
option(HPCCS_FAST_MATH "Use fast floating point (-ffast-math)"        ON)

find_package(OpenMP REQUIRED COMPONENTS CXX)

add_executable(hpccs
  src/atomMLJ.cpp
  src/diffeq_deriv.cpp
  src/fhandler.cpp
  src/globals.cpp
  src/gsang.cpp
  src/hpccs.cpp
  src/mobil2.cpp
  src/molecule.cpp
  src/molframe.cpp
  src/potentialHe.cpp
  src/potentialN2.cpp
  src/rotate.cpp
)

# Sources include headers as <headers/...>, so the repository root is the include dir
# (no INC_DIR to edit).
target_include_directories(hpccs PRIVATE ${PROJECT_SOURCE_DIR})

# C++11 without GNU extensions
set_target_properties(hpccs PROPERTIES
  CXX_STANDARD 11
  CXX_STANDARD_REQUIRED ON
  CXX_EXTENSIONS OFF
)

target_link_libraries(hpccs PRIVATE OpenMP::OpenMP_CXX)

# Compiler flags for GCC/Clang and Intel
set(_is_release $<OR:$<CONFIG:Release>,$<CONFIG:RelWithDebInfo>,$<CONFIG:MinSizeRel>>)
if(CMAKE_CXX_COMPILER_ID STREQUAL "Intel")              # classic icpc
  target_compile_options(hpccs PRIVATE $<${_is_release}:-O2> -parallel)
  target_link_options(hpccs PRIVATE -parallel)
  if(HPCCS_FAST_MATH)
    target_compile_options(hpccs PRIVATE "SHELL:-fp-model fast")
  endif()
  if(HPCCS_NATIVE)
    target_compile_options(hpccs PRIVATE -xHost)
  endif()
elseif(CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM")      # icpx
  target_compile_options(hpccs PRIVATE $<${_is_release}:-O2>)
  if(HPCCS_FAST_MATH)
    target_compile_options(hpccs PRIVATE -fp-model=fast)
  endif()
  if(HPCCS_NATIVE)
    # -xHost = -march=native; on an i7-11700K it is ~20 % faster than -xCORE-AVX2 (AVX-512)
    target_compile_options(hpccs PRIVATE -xHost)
  endif()
  # Find libiomp5.so at run time without sourcing setvars.sh
  get_filename_component(_cxx_dir ${CMAKE_CXX_COMPILER} DIRECTORY)
  find_library(HPCCS_IOMP5 iomp5 HINTS ${_cxx_dir}/../lib ENV LIBRARY_PATH)
  if(HPCCS_IOMP5)
    get_filename_component(_iomp5_dir ${HPCCS_IOMP5} DIRECTORY)
    set_property(TARGET hpccs APPEND PROPERTY BUILD_RPATH ${_iomp5_dir})
    set_property(TARGET hpccs APPEND PROPERTY INSTALL_RPATH ${_iomp5_dir})
  endif()
else()                                                 # GCC, Clang
  target_compile_options(hpccs PRIVATE $<${_is_release}:-O3>)
  if(HPCCS_FAST_MATH)
    target_compile_options(hpccs PRIVATE -ffast-math)
  else()
    # Without it the N2 potential is ~3x slower (see README)
    target_compile_options(hpccs PRIVATE -fno-math-errno)
  endif()
  if(HPCCS_NATIVE)
    target_compile_options(hpccs PRIVATE -march=native -mtune=native -mfma)
  endif()
endif()

# Do not define NDEBUG in Release (the code never did)
foreach(_cfg RELEASE RELWITHDEBINFO MINSIZEREL)
  string(REPLACE "-DNDEBUG" "" CMAKE_CXX_FLAGS_${_cfg} "${CMAKE_CXX_FLAGS_${_cfg}}")
endforeach()

if(HPCCS_LTO)
  include(CheckIPOSupported)
  check_ipo_supported(RESULT _ipo_ok OUTPUT _ipo_msg)
  if(_ipo_ok)
    set_property(TARGET hpccs PROPERTY INTERPROCEDURAL_OPTIMIZATION ON)
  else()
    message(WARNING "HPCCS_LTO=ON but LTO is not supported: ${_ipo_msg}")
  endif()
endif()

message(STATUS "HPCCS: ${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}, "
               "build type ${CMAKE_BUILD_TYPE}, LTO=${HPCCS_LTO}, "
               "NATIVE=${HPCCS_NATIVE}, FAST_MATH=${HPCCS_FAST_MATH}")
