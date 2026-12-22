cmake_minimum_required(VERSION 3.16)
set(options -ffast-math -ffinite-math-only)
if(MSVC_COMPILER)
    set(options /fp:fast)
endif()
file(REMOVE_RECURSE "${TEST_DIR}")
foreach(option IN LISTS options)
    string(MAKE_C_IDENTIFIER "${option}" name)
    set(build "${TEST_DIR}/${name}")
    set(command "${CMAKE_COMMAND}" -S "${LIBIGL_SOURCE_DIR}/tests/cmake/predicates_fast_math"
        -B "${build}" -G "${GENERATOR}" "-DCMAKE_CXX_COMPILER=${CXX_COMPILER}"
        "-DCMAKE_CXX_COMPILER_TARGET=${CXX_COMPILER_TARGET}" "-DCMAKE_CXX_FLAGS=${CXX_FLAGS}"
        "-DLIBIGL_SOURCE_DIR=${LIBIGL_SOURCE_DIR}" "-DEIGEN_INCLUDE_DIR=${EIGEN_INCLUDE_DIR}"
        "-DPREDICATES_SOURCE_DIR=${PREDICATES_SOURCE_DIR}" "-DMATH_OPTION=${option}")
    if(GENERATOR_PLATFORM)
        list(APPEND command -A "${GENERATOR_PLATFORM}")
    endif()
    if(GENERATOR_TOOLSET)
        list(APPEND command -T "${GENERATOR_TOOLSET}")
    endif()
    execute_process(COMMAND ${command} RESULT_VARIABLE configured
        OUTPUT_VARIABLE output ERROR_VARIABLE error TIMEOUT 30)
    if(NOT configured EQUAL 0)
        message(FATAL_ERROR "Could not configure rejection test: ${output}\n${error}")
    endif()
    execute_process(COMMAND "${CMAKE_COMMAND}" --build "${build}" --config Release --parallel 4
        RESULT_VARIABLE built OUTPUT_VARIABLE output ERROR_VARIABLE error TIMEOUT 60)
    if(built EQUAL 0 OR NOT "${output}${error}" MATCHES "Exact metric predicates require fast-math")
        message(FATAL_ERROR "${option} was not rejected with the expected diagnostic: ${output}\n${error}")
    endif()
endforeach()
file(REMOVE_RECURSE "${TEST_DIR}")
