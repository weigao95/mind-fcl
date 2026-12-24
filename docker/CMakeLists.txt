# Programs of the replication. mind-fcl is used header-only.
cmake_minimum_required(VERSION 3.10)
project(mind_fcl_replication CXX)
set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
find_package(Eigen3 REQUIRED)
find_library(CCD_LIBRARY ccd REQUIRED)
set(MIND_FCL ${CMAKE_CURRENT_SOURCE_DIR}/.. CACHE PATH "mind-fcl source")
set(SSE -mfpmath=sse -msse -msse2 -msse3 -mssse3)  # flags of the authors

# Copy of the headers with the shortcut (paper Sec. III-D) switched off
set(NS_DIR ${CMAKE_CURRENT_BINARY_DIR}/no_shortcut)
file(MAKE_DIRECTORY ${NS_DIR})
file(COPY ${MIND_FCL}/include DESTINATION ${NS_DIR})
set(HPP ${NS_DIR}/include/fcl/cvx_collide/mpr_incremental_penetration.hpp)
file(READ ${HPP} TEXT)
set(OLD "if (distance_on_direction_lb >\n        distance_ub_on_new_supporting_plane + tolerance) {")
string(FIND "${TEXT}" "${OLD}" POS)
if(POS EQUAL -1)
  message(FATAL_ERROR "shortcut condition not found")
endif()
string(REPLACE "${OLD}" "if (false) {" TEXT "${TEXT}")
file(WRITE ${HPP} "${TEXT}")

add_library(variant_with OBJECT mpr_variant.cpp)
target_include_directories(variant_with PRIVATE ${MIND_FCL}/include ${MIND_FCL}/test)
target_compile_definitions(variant_with PRIVATE VARIANT_FACTORY=makeWithShortcut)
add_library(variant_without OBJECT mpr_variant.cpp)
target_include_directories(variant_without PRIVATE ${NS_DIR}/include ${MIND_FCL}/test)
target_compile_definitions(variant_without PRIVATE
  VARIANT_FACTORY=makeNoShortcut fcl=fcl_no_shortcut)

# Corrected EPA of the original FCL, from the headers of the Ubuntu package
add_library(upstream_epa OBJECT upstream_epa.cpp)
target_compile_definitions(upstream_epa PRIVATE fcl=fcl_upstream)

add_executable(pd_benchmark pd_benchmark.cpp $<TARGET_OBJECTS:upstream_epa>
  $<TARGET_OBJECTS:variant_with> $<TARGET_OBJECTS:variant_without>)
target_include_directories(pd_benchmark PRIVATE ${MIND_FCL}/include ${MIND_FCL}/test)
target_link_libraries(pd_benchmark ${CCD_LIBRARY})

add_executable(fcl_original fcl_original.cpp)
target_link_libraries(fcl_original fcl ${CCD_LIBRARY})

foreach(t upstream_epa variant_with variant_without pd_benchmark fcl_original)
  target_include_directories(${t} PRIVATE ${EIGEN3_INCLUDE_DIR})
  target_compile_options(${t} PRIVATE ${SSE})
endforeach()
