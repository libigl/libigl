cmake_minimum_required(VERSION 3.16)
project(libigl_package_producer LANGUAGES C CXX)

if(EXTERNAL_EIGEN)
    add_library(Eigen3::Eigen INTERFACE IMPORTED)
    set_target_properties(Eigen3::Eigen PROPERTIES
        INTERFACE_INCLUDE_DIRECTORIES "${EIGEN_INCLUDE_DIR}")
endif()
set(FETCHCONTENT_SOURCE_DIR_EIGEN "${EIGEN_INCLUDE_DIR}" CACHE PATH "" FORCE)
add_subdirectory("${LIBIGL_SOURCE_DIR}" libigl)
# Exercise the real static export/install rules without rebuilding all of core
# for every packaging scenario. This primitive has no other libigl dependencies.
if(LIBIGL_USE_STATIC_LIBRARY)
    set_property(TARGET igl_core PROPERTY SOURCES "${LIBIGL_SOURCE_DIR}/include/igl/cross.cpp")
endif()
