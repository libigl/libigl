cmake_minimum_required(VERSION 3.16)
foreach(required LIBIGL_SOURCE_DIR EIGEN_INCLUDE_DIR TEST_DIR GENERATOR)
    if(NOT DEFINED ${required} OR "${${required}}" STREQUAL "")
        message(FATAL_ERROR "Set ${required}")
    endif()
endforeach()

function(REQUIRE)
    execute_process(COMMAND ${ARGV} RESULT_VARIABLE result
        OUTPUT_VARIABLE output ERROR_VARIABLE error TIMEOUT 120)
    if(NOT result EQUAL 0)
        message(FATAL_ERROR "Command failed (${result}): ${ARGV}\n${output}\n${error}")
    endif()
endfunction()

file(REMOVE_RECURSE "${TEST_DIR}")
set(build "${TEST_DIR}/build")
set(common
    -G "${GENERATOR}"
    "-DCMAKE_CXX_COMPILER=${CXX_COMPILER}"
    "-DCMAKE_C_COMPILER=${C_COMPILER}"
    -DCMAKE_BUILD_TYPE=Release
    "-DCMAKE_CXX_COMPILER_TARGET=${CXX_COMPILER_TARGET}"
    "-DCMAKE_C_COMPILER_TARGET=${C_COMPILER_TARGET}"
    "-DCMAKE_CXX_FLAGS=${CXX_FLAGS}"
    "-DCMAKE_C_FLAGS=${C_FLAGS}"
    "-DLIBIGL_SOURCE_DIR=${LIBIGL_SOURCE_DIR}"
    "-DFETCHCONTENT_SOURCE_DIR_EIGEN=${EIGEN_INCLUDE_DIR}")
if(GENERATOR_PLATFORM)
    list(APPEND common -A "${GENERATOR_PLATFORM}")
endif()
if(GENERATOR_TOOLSET)
    list(APPEND common -T "${GENERATOR_TOOLSET}")
endif()
REQUIRE("${CMAKE_COMMAND}" -S "${CMAKE_CURRENT_LIST_DIR}/fetchcontent_cmp0169"
    -B "${build}" ${common})
REQUIRE("${CMAKE_COMMAND}" --build "${build}" --config Release --parallel 4)
REQUIRE("${CMAKE_COMMAND}" -E chdir "${build}" "${CMAKE_CTEST_COMMAND}"
    -C Release --output-on-failure)
file(REMOVE_RECURSE "${TEST_DIR}")
