cmake_minimum_required(VERSION 3.16)
project(mpsp_interdiction CXX)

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
find_library(GUROBI_CXX_LIBRARY NAMES gurobi_c++ HINTS "${GUROBI_HOME}/lib" REQUIRED)
find_library(GUROBI_LIBRARY NAMES gurobi130 gurobi120 gurobi110 HINTS "${GUROBI_HOME}/lib" REQUIRED)
message(STATUS "Gurobi: ${GUROBI_LIBRARY}")

find_package(Threads REQUIRED)

add_library(apsp_core STATIC
  src/instance.cpp
  src/shortest_paths.cpp
  src/enumeration.cpp
  src/big_m.cpp
  src/heuristics.cpp
  src/solver.cpp)
target_include_directories(apsp_core PUBLIC src ${GUROBI_INCLUDE_DIR})
target_link_libraries(apsp_core PUBLIC ${GUROBI_CXX_LIBRARY} ${GUROBI_LIBRARY} Threads::Threads)

# Generic MPSP executable (APSP if --pairs is not supplied). Independent of
# the legacy apsp_solve main and its established experimental scripts.
add_executable(mpsp_solve src/mpsp_solve.cpp)
target_link_libraries(mpsp_solve PRIVATE apsp_core)
target_compile_definitions(mpsp_solve PRIVATE APSP_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
set_target_properties(mpsp_solve PROPERTIES BUILD_RPATH "${GUROBI_HOME}/lib")

add_executable(apsp_solve src/main.cpp)
target_link_libraries(apsp_solve PRIVATE apsp_core)
target_compile_definitions(apsp_solve PRIVATE APSP_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
set_target_properties(apsp_solve PROPERTIES BUILD_RPATH "${GUROBI_HOME}/lib")

# Tests: unit checks on the paper examples, then every method against the
# brute-force optimum on the small instances.
enable_testing()
add_executable(apsp_tests tests/test_main.cpp)
target_link_libraries(apsp_tests PRIVATE apsp_core)
target_compile_definitions(apsp_tests PRIVATE APSP_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
set_target_properties(apsp_tests PROPERTIES BUILD_RPATH "${GUROBI_HOME}/lib")
add_test(NAME unit COMMAND apsp_tests)
# Paper's rules (top, flow, rtop, rflow) with the compact formulation against
# brute force; fails on any wrong result, a time limit is not a failure.
add_test(NAME battery_small
  COMMAND apsp_solve ${CMAKE_CURRENT_SOURCE_DIR}/../data/instances/small
          --model compact
          --big-m top_n1_tight flow rooted_top rooted_flow
          --check-optimum --jobs 6 --time-limit 60 --quiet
          --summary ${CMAKE_CURRENT_BINARY_DIR}/test_battery.csv)

# Independent MPSP regression campaign: APSP fallback and sparse requested pairs,
# three aggregations x three lifting rules, checked against exact enumeration.
foreach(pair_mode all sparse)
  foreach(aggregation global root pair)
    foreach(lifting standard tree exact)
      set(test_name mpsp_${pair_mode}_${aggregation}_${lifting})
      if(pair_mode STREQUAL "all")
        add_test(NAME ${test_name}
          COMMAND mpsp_solve ${CMAKE_CURRENT_SOURCE_DIR}/tests/mpsp_small.txt
          --model benders --aggregation ${aggregation} --lifting ${lifting}
          --check-optimum --time-limit 60)
      else()
        add_test(NAME ${test_name}
          COMMAND mpsp_solve ${CMAKE_CURRENT_SOURCE_DIR}/tests/mpsp_small.txt
          --pairs ${CMAKE_CURRENT_SOURCE_DIR}/tests/mpsp_pairs.txt
          --model benders --aggregation ${aggregation} --lifting ${lifting}
          --check-optimum --time-limit 60)
      endif()
    endforeach()
  endforeach()
endforeach()
add_test(NAME mpsp_sparse_compact
  COMMAND mpsp_solve ${CMAKE_CURRENT_SOURCE_DIR}/tests/mpsp_small.txt
  --pairs ${CMAKE_CURRENT_SOURCE_DIR}/tests/mpsp_pairs.txt
  --model compact --lp-bound --check-optimum --time-limit 60)
add_test(NAME mpsp_apsp_compact
  COMMAND mpsp_solve ${CMAKE_CURRENT_SOURCE_DIR}/tests/mpsp_small.txt
  --model compact --check-optimum --time-limit 60)
# Destination-aware penalties (sparse pairs), against exact enumeration.
foreach(rule dtop dflow)
  add_test(NAME mpsp_sparse_compact_${rule}
    COMMAND mpsp_solve ${CMAKE_CURRENT_SOURCE_DIR}/tests/mpsp_small.txt
    --pairs ${CMAKE_CURRENT_SOURCE_DIR}/tests/mpsp_pairs.txt
    --model compact --big-m ${rule} --check-optimum --time-limit 60)
endforeach()
# Supervalid inequalities on the requested pairs, against exact enumeration.
foreach(svi basic cardinality)
  add_test(NAME mpsp_sparse_compact_svi_${svi}
    COMMAND mpsp_solve ${CMAKE_CURRENT_SOURCE_DIR}/tests/mpsp_small.txt
    --pairs ${CMAKE_CURRENT_SOURCE_DIR}/tests/mpsp_pairs.txt
    --model compact --svi ${svi} --check-optimum --time-limit 60)
endforeach()
add_test(NAME mpsp_sparse_covering
  COMMAND mpsp_solve ${CMAKE_CURRENT_SOURCE_DIR}/tests/mpsp_small.txt
  --pairs ${CMAKE_CURRENT_SOURCE_DIR}/tests/mpsp_pairs.txt
  --model covering --check-optimum --time-limit 60)

