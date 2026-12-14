cmake_minimum_required(VERSION 3.13)
project(r13tf CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

option(R13TF_OPENMP "Use OpenMP threads" ON)

file(GLOB_RECURSE R13TF_SOURCES CONFIGURE_DEPENDS ${CMAKE_SOURCE_DIR}/src/*.cpp)

foreach(DIMN 1 2)
  add_executable(r13tf${DIMN}d ${R13TF_SOURCES})
  target_compile_definitions(r13tf${DIMN}d PRIVATE SPACEDIM=${DIMN})
  target_compile_options(r13tf${DIMN}d PRIVATE -Wall -Wextra)
  if(R13TF_OPENMP)
    find_package(OpenMP)
    if(OpenMP_CXX_FOUND)
      target_link_libraries(r13tf${DIMN}d PRIVATE OpenMP::OpenMP_CXX)
    endif()
  endif()
endforeach()

# Check of the direct elliptic solver (residual of random problems for every
# boundary combination): build/test_elliptic1d, build/test_elliptic2d.
# Run them with ctest from the build directory.
enable_testing()
foreach(DIMN 1 2)
  add_executable(test_elliptic${DIMN}d ${CMAKE_SOURCE_DIR}/tests/test_elliptic.cpp
                 ${CMAKE_SOURCE_DIR}/src/numerics/Elliptic.cpp ${CMAKE_SOURCE_DIR}/src/mesh/Field.cpp)
  target_compile_definitions(test_elliptic${DIMN}d PRIVATE SPACEDIM=${DIMN})
  add_test(NAME elliptic${DIMN}d COMMAND test_elliptic${DIMN}d)
endforeach()
