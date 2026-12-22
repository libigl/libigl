# Minimal downstream project that consumes an *installed* libigl through find_package().
#
# CI builds and installs libigl with one compiler, then builds this project with another (e.g.
# MSVC-built libigl consumed by clang++). It fails if the installed targets carry usage
# requirements that only libigl's own compiler accepts (see libigl#2590).
#
# Configure with -DCMAKE_PREFIX_PATH=<prefix>.
cmake_minimum_required(VERSION 3.16)
project(libigl_install_consumer CXX)

find_package(libigl 2.5 CONFIG REQUIRED)

add_executable(consumer main.cpp)
target_link_libraries(consumer PRIVATE igl::core)

enable_testing()
add_test(NAME consumer COMMAND consumer)
