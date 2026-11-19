cmake_minimum_required(VERSION 3.16)
project(mpsp_interdiction CXX)

if(WIN32 AND CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
  message(FATAL_ERROR
    "The Windows Gurobi C++ library is built for MSVC. Use MSVC on Windows "
    "or build in WSL/Linux with the Linux Gurobi distribution.")
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG")
add_compile_options(-Wall -Wextra -Wpedantic)

# Gurobi: set GUROBI_HOME (environment or -DGUROBI_HOME=...) to the directory
# that contains include/ and lib/ (e.g. .../gurobi1302/linux64).
if(NOT GUROBI_HOME)
  set(GUROBI_HOME "$ENV{GUROBI_HOME}")
endif()
find_path(GUROBI_INCLUDE_DIR gurobi_c++.h HINTS "${GUROBI_HOME}/include" REQUIRED)
if(WIN32)
  # Windows releases append the supported Visual Studio runtime.  Some CMake
  # versions do not discover the plus signs in these library names reliably.
  foreach(GUROBI_CXX_NAME gurobi_c++md2022.lib gurobi_c++md2019.lib gurobi_c++md2017.lib)
    if(EXISTS "${GUROBI_HOME}/lib/${GUROBI_CXX_NAME}")
      set(GUROBI_CXX_LIBRARY "${GUROBI_HOME}/lib/${GUROBI_CXX_NAME}")
      break()
    endif()
  endforeach()
else()
  find_library(GUROBI_CXX_LIBRARY NAMES gurobi_c++ HINTS "${GUROBI_HOME}/lib")
endif()
if(NOT GUROBI_CXX_LIBRARY)
  message(FATAL_ERROR "Could not find the Gurobi C++ library in ${GUROBI_HOME}/lib")
endif()
find_library(GUROBI_LIBRARY NAMES gurobi130 gurobi120 gurobi110 HINTS "${GUROBI_HOME}/lib" REQUIRED)
message(STATUS "Gurobi: ${GUROBI_LIBRARY}")

find_package(Threads REQUIRED)

add_library(apsp_core STATIC
  src/instance.cpp
  src/shortest_paths.cpp
  src/enumeration.cpp
  src/big_m.cpp
  src/solver.cpp)
target_include_directories(apsp_core PUBLIC src ${GUROBI_INCLUDE_DIR})
target_link_libraries(apsp_core PUBLIC ${GUROBI_CXX_LIBRARY} ${GUROBI_LIBRARY} Threads::Threads)

# MPSP executable for all pairs when --pairs is absent and prescribed pairs
# otherwise.
add_executable(mpsp_solve src/mpsp_solve.cpp)
target_link_libraries(mpsp_solve PRIVATE apsp_core)
target_compile_definitions(mpsp_solve PRIVATE APSP_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
set_target_properties(mpsp_solve PROPERTIES BUILD_RPATH "${GUROBI_HOME}/lib")

add_executable(apsp_solve src/main.cpp)
target_link_libraries(apsp_solve PRIVATE apsp_core)
target_compile_definitions(apsp_solve PRIVATE APSP_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
set_target_properties(apsp_solve PROPERTIES BUILD_RPATH "${GUROBI_HOME}/lib")

# Tests: exact checks for the formulations and penalty rules used in the paper.
enable_testing()
add_test(NAME battery_small
  COMMAND apsp_solve ${CMAKE_CURRENT_SOURCE_DIR}/../data/instances/small
          --model compact
          --big-m top_n1_tight flow rooted_top rooted_flow
          --check-optimum --jobs 6 --time-limit 60 --quiet
          --summary ${CMAKE_CURRENT_BINARY_DIR}/test_battery.csv)
add_test(NAME rooted_detour_small
  COMMAND apsp_solve ${CMAKE_CURRENT_SOURCE_DIR}/../data/instances/small/er_n10_p0.5_L10_unit_s1_b1.txt
          --model compact --big-m rooted_detour --big-m-time-limit 60
          --check-optimum --time-limit 60 --quiet)
add_test(NAME mpsp_all_pairs_compact
  COMMAND mpsp_solve ${CMAKE_CURRENT_SOURCE_DIR}/tests/mpsp_small.txt
          --model compact --lp-bound --check-optimum --time-limit 60)
foreach(rule dtop dflow)
  add_test(NAME mpsp_sparse_compact_${rule}
    COMMAND mpsp_solve ${CMAKE_CURRENT_SOURCE_DIR}/tests/mpsp_small.txt
            --pairs ${CMAKE_CURRENT_SOURCE_DIR}/tests/mpsp_pairs.txt
            --model compact --big-m ${rule} --check-optimum --time-limit 60)
endforeach()
add_test(NAME mpsp_sparse_compact_svi
  COMMAND mpsp_solve ${CMAKE_CURRENT_SOURCE_DIR}/tests/mpsp_small.txt
          --pairs ${CMAKE_CURRENT_SOURCE_DIR}/tests/mpsp_pairs.txt
          --model compact --big-m dflow --svi cardinality --svi-cutoff
          --check-optimum --time-limit 60)
add_test(NAME mpsp_sparse_covering
  COMMAND mpsp_solve ${CMAKE_CURRENT_SOURCE_DIR}/tests/mpsp_small.txt
          --pairs ${CMAKE_CURRENT_SOURCE_DIR}/tests/mpsp_pairs.txt
          --model covering --check-optimum --time-limit 60)

