# Test package discovery, bundled/external Eigen, relocation, and disabled install.
cmake_minimum_required(VERSION 3.16)
function(run)
    execute_process(COMMAND ${ARGV} RESULT_VARIABLE result
        OUTPUT_VARIABLE output ERROR_VARIABLE error TIMEOUT 90)
    if(NOT result EQUAL 0)
        message(FATAL_ERROR "Command failed (${result}): ${ARGV}\n${output}\n${error}")
    endif()
endfunction()

set(fixture "${CMAKE_CURRENT_LIST_DIR}/installed_package")
set(common -G "${GENERATOR}" "-DCMAKE_CXX_COMPILER=${CXX_COMPILER}"
    "-DCMAKE_C_COMPILER=${C_COMPILER}" -DCMAKE_BUILD_TYPE=Release
    "-DCMAKE_CXX_COMPILER_TARGET=${CXX_COMPILER_TARGET}" "-DCMAKE_C_COMPILER_TARGET=${C_COMPILER_TARGET}"
    "-DCMAKE_CXX_FLAGS=${CXX_FLAGS}" "-DCMAKE_C_FLAGS=${C_FLAGS}"
    "-DLIBIGL_SOURCE_DIR=${LIBIGL_SOURCE_DIR}" "-DEIGEN_INCLUDE_DIR=${EIGEN_INCLUDE_DIR}")
if(GENERATOR_PLATFORM)
    list(APPEND common -A "${GENERATOR_PLATFORM}")
endif()
if(GENERATOR_TOOLSET)
    list(APPEND common -T "${GENERATOR_TOOLSET}")
endif()
# Only remove the fixture directory owned by this test.
file(REMOVE_RECURSE "${TEST_DIR}")
file(MAKE_DIRECTORY "${TEST_DIR}/external-eigen")
file(WRITE "${TEST_DIR}/external-eigen/Eigen3Config.cmake"
    "add_library(Eigen3::Eigen INTERFACE IMPORTED)\nset_target_properties(Eigen3::Eigen PROPERTIES INTERFACE_INCLUDE_DIRECTORIES \"${EIGEN_INCLUDE_DIR}\")\n")
foreach(mode bundled external disabled)
    set(build "${TEST_DIR}/${mode}-build")
    set(prefix "${TEST_DIR}/${mode}-install")
    set(relocated "${TEST_DIR}/${mode}-relocated")
    set(install ON)
    set(external OFF)
    if(mode STREQUAL external)
        set(external ON)
    elseif(mode STREQUAL disabled)
        set(install OFF)
    endif()
    # Multiple libdir components expose an incorrect INSTALL_DESTINATION even
    # when the default lib/ layout happens to have the same directory depth.
    run("${CMAKE_COMMAND}" -S "${fixture}/producer" -B "${build}" ${common}
        "-DLIBIGL_USE_STATIC_LIBRARY=${STATIC}" "-DLIBIGL_INSTALL=${install}"
        "-DEXTERNAL_EIGEN=${external}" "-DCMAKE_INSTALL_PREFIX=${prefix}"
        -DCMAKE_INSTALL_LIBDIR=lib/test-architecture)
    run("${CMAKE_COMMAND}" --build "${build}" --config Release --parallel 4)
    run("${CMAKE_COMMAND}" --install "${build}" --config Release)
    if(mode STREQUAL disabled)
        file(GLOB_RECURSE installed "${prefix}/*")
        if(installed)
            message(FATAL_ERROR "LIBIGL_INSTALL=OFF installed files: ${installed}")
        endif()
        continue()
    endif()
    if(external AND EXISTS "${prefix}/include/Eigen")
        message(FATAL_ERROR "External Eigen was installed by libigl")
    endif()
    file(RENAME "${prefix}" "${relocated}")
    foreach(consumer prefix legacy preexisting)
        set(consumer_build "${TEST_DIR}/${mode}-${consumer}")
        set(options "-DCMAKE_PREFIX_PATH=${relocated}" "-DEXPECTED_PREFIX=${relocated}")
        if(consumer STREQUAL legacy)
            list(APPEND options "-Dlibigl_DIR=${relocated}/lib/test-architecture/cmake/igl")
        elseif(consumer STREQUAL preexisting)
            list(APPEND options -DPREEXISTING_EIGEN=ON)
        endif()
        if(external)
            list(APPEND options "-DEigen3_DIR=${TEST_DIR}/external-eigen")
        else()
            # A bundled installation must not attempt to find a separate Eigen.
            list(APPEND options -DCMAKE_DISABLE_FIND_PACKAGE_Eigen3=ON)
        endif()
        run("${CMAKE_COMMAND}" -S "${fixture}/consumer" -B "${consumer_build}" ${common} ${options})
        run("${CMAKE_COMMAND}" --build "${consumer_build}" --config Release --parallel 4)
        run("${CMAKE_COMMAND}" -E chdir "${consumer_build}"
            "${CMAKE_CTEST_COMMAND}" -C Release --output-on-failure)
    endforeach()
    message(STATUS "${mode}: prefix, version, relocation, legacy path and existing Eigen passed")
endforeach()
file(REMOVE_RECURSE "${TEST_DIR}")
