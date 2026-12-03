cmake_minimum_required(VERSION 3.16)
project(predicate_fast_math_rejection LANGUAGES CXX)
file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/check.cpp"
    "#include <igl/predicates/exact_point_triangle_kernel.h>\n")
add_library(check OBJECT "${CMAKE_CURRENT_BINARY_DIR}/check.cpp")
target_compile_features(check PRIVATE cxx_std_17)
target_include_directories(check PRIVATE "${LIBIGL_SOURCE_DIR}/include"
    "${EIGEN_INCLUDE_DIR}" "${PREDICATES_SOURCE_DIR}")
target_compile_options(check PRIVATE "${MATH_OPTION}")
