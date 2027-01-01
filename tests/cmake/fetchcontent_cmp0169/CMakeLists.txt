cmake_minimum_required(VERSION 3.16)
project(libigl_fetchcontent_cmp0169 LANGUAGES C CXX)

if(POLICY CMP0169)
    cmake_policy(SET CMP0169 NEW)
endif()

set(LIBIGL_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(LIBIGL_BUILD_TUTORIALS OFF CACHE BOOL "" FORCE)
set(LIBIGL_INSTALL OFF CACHE BOOL "" FORCE)

add_subdirectory("${LIBIGL_SOURCE_DIR}" libigl)

add_executable(fetchcontent_consumer main.cpp)
target_link_libraries(fetchcontent_consumer PRIVATE igl::core)

function(CHECK target)
    if(NOT TARGET ${target})
        message(FATAL_ERROR "Missing target: ${target}")
    endif()
endfunction()
CHECK(Eigen3::Eigen)
CHECK(igl::core)

enable_testing()
add_test(NAME fetchcontent_consumer COMMAND fetchcontent_consumer)
