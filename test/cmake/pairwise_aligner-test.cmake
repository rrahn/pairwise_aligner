# -----------------------------------------------------------------------------------------------------
# Copyright (c) 2006-2021, Knut Reinert & Freie Universität Berlin
# Copyright (c) 2016-2021, Knut Reinert & MPI für molekulare Genetik
# This file may be used, modified and/or redistributed under the terms of the 3-clause BSD-License
# shipped with this file and also available at: https://github.com/rrahn/pairwise_aligner/blob/master/LICENSE.md
# -----------------------------------------------------------------------------------------------------

cmake_minimum_required (VERSION 3.14)

find_package (pairwise_aligner REQUIRED
              HINTS ${CMAKE_CURRENT_LIST_DIR}/../../build_system)

include (CheckCXXSourceCompiles)
include (FindPackageHandleStandardArgs)
include (FindPackageMessage)

option (PAIRWISE_ALIGNER_TEST_BUILD_OFFLINE "Skip the update step of external projects." OFF)
option (PAIRWISE_ALIGNER_BENCHMARK_ALIGN_LOOPS "Pass -falign-loops=32 to the benchmark builds." ON)

list (APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_LIST_DIR}")
include (configure_simd_flags)

macro (pairwise_aligner_test_component VAR target_source_file component_name_)
    string (TOUPPER "${component_name_}" _component_name)
    get_filename_component (_target_relative_path "${target_source_file}" DIRECTORY)
    get_filename_component (_target_name "${target_source_file}" NAME)
    string (REGEX REPLACE "\\..*$" "" _target_name "${_target_name}")

    if (_component_name STREQUAL "TARGET_NAME")
        set (${VAR} "${_target_name}")
    elseif (_component_name MATCHES "TEST_NAME|TARGET_UNIQUE_NAME")
        if (_target_relative_path)
            set (${VAR} "${_target_relative_path}/${_target_name}")
        else ()
            set (${VAR} "${_target_name}")
        endif ()
        if (_component_name STREQUAL "TARGET_UNIQUE_NAME")
            string (REPLACE "/" "-" ${VAR} "${${VAR}}")
        endif ()
    elseif (_component_name STREQUAL "TARGET_PATH")
        set (${VAR} "${_target_relative_path}")
    endif ()

    unset (_target_name)
    unset (_target_relative_path)
    unset (_component_name)
endmacro ()

macro (add_subdirectories)
    file (GLOB _children RELATIVE "${CMAKE_CURRENT_LIST_DIR}" "${CMAKE_CURRENT_LIST_DIR}/*")
    foreach (_child IN LISTS _children)
        if (IS_DIRECTORY "${CMAKE_CURRENT_LIST_DIR}/${_child}"
            AND EXISTS "${CMAKE_CURRENT_LIST_DIR}/${_child}/CMakeLists.txt")
            add_subdirectory ("${_child}")
        endif ()
    endforeach ()
    unset (_children)
    unset (_child)
endmacro ()

function (pairwise_aligner_require_ccache)
    find_program (CCACHE_PROGRAM ccache)
    if (CCACHE_PROGRAM)
        set (CMAKE_CXX_COMPILER_LAUNCHER "${CCACHE_PROGRAM}" PARENT_SCOPE)
    endif ()
endfunction ()

function (pairwise_aligner_require_test)
    if (NOT TARGET gtest)
        CPMAddPackage (NAME googletest
                       GITHUB_REPOSITORY google/googletest
                       GIT_TAG v1.15.2
                       OPTIONS "INSTALL_GTEST OFF" "BUILD_GMOCK OFF")
    endif ()
    enable_testing ()
endfunction ()

function (pairwise_aligner_require_benchmark)
    if (NOT TARGET benchmark::benchmark)
        CPMAddPackage (NAME benchmark
                       GITHUB_REPOSITORY google/benchmark
                       GIT_TAG v1.9.1
                       OPTIONS "BENCHMARK_ENABLE_TESTING OFF" "BENCHMARK_ENABLE_INSTALL OFF")
    endif ()
endfunction ()

if (NOT TARGET seqan::pairwise_aligner::test)
    string (REPLACE " " ";" SIMD_FLAGS "${PAIRWISE_ALIGNER_SIMD_CXX_FLAGS}")
    set (COMPILE_OPTIONS "-pedantic" "-Wall" "-Wextra" "-Werror" ${SIMD_FLAGS})

    add_library (pairwise_aligner_test INTERFACE)
    target_compile_options (pairwise_aligner_test INTERFACE ${COMPILE_OPTIONS})
    target_link_libraries (pairwise_aligner_test INTERFACE "seqan::pairwise_aligner" "pthread")
    add_library (seqan::pairwise_aligner::test ALIAS pairwise_aligner_test)

    unset (SIMD_FLAGS)
    unset (COMPILE_OPTIONS)
endif ()

if (NOT TARGET seqan::pairwise_aligner::test::performance)
    add_library (pairwise_aligner_test_performance INTERFACE)
    target_link_libraries (pairwise_aligner_test_performance INTERFACE "seqan::pairwise_aligner::test" "benchmark::benchmark")
    if (PAIRWISE_ALIGNER_BENCHMARK_ALIGN_LOOPS)
        target_compile_options (pairwise_aligner_test_performance INTERFACE "-falign-loops=32")
    endif ()
    add_library (seqan::pairwise_aligner::test::performance ALIAS pairwise_aligner_test_performance)
endif ()

if (NOT TARGET seqan::pairwise_aligner::test::unit)
    add_library (pairwise_aligner_test_unit INTERFACE)
    target_link_libraries (pairwise_aligner_test_unit INTERFACE "seqan::pairwise_aligner::test" "gtest_main" "gtest")
    add_library (seqan::pairwise_aligner::test::unit ALIAS pairwise_aligner_test_unit)
endif ()

if (NOT TARGET seqan::pairwise_aligner::test::coverage)
    add_library (pairwise_aligner_test_coverage INTERFACE)
    target_compile_options (pairwise_aligner_test_coverage INTERFACE "--coverage" "-fprofile-arcs" "-ftest-coverage")
    find_program (CCACHE_PROGRAM ccache)
    if (CCACHE_PROGRAM)
        target_compile_options (pairwise_aligner_test_coverage INTERFACE "--ccache-skip" "-fprofile-abs-path")
    else ()
        target_compile_options (pairwise_aligner_test_coverage INTERFACE "-fprofile-abs-path")
    endif ()
    target_link_libraries (pairwise_aligner_test_coverage INTERFACE "seqan::pairwise_aligner::test::unit" "gcov")
    add_library (seqan::pairwise_aligner::test::coverage ALIAS pairwise_aligner_test_coverage)
endif ()

if (NOT TARGET seqan::pairwise_aligner::test::header)
    add_library (pairwise_aligner_test_header INTERFACE)
    target_link_libraries (pairwise_aligner_test_header INTERFACE "seqan::pairwise_aligner::test::unit")
    target_link_libraries (pairwise_aligner_test_header INTERFACE "seqan::pairwise_aligner::test::performance")
    target_compile_definitions (pairwise_aligner_test_header INTERFACE -DPAIRWISE_ALIGNER_DISABLE_DEPRECATED_WARNINGS)
    target_compile_definitions (pairwise_aligner_test_header INTERFACE -DPAIRWISE_ALIGNER_HEADER_TEST)
    add_library (seqan::pairwise_aligner::test::header ALIAS pairwise_aligner_test_header)
endif ()
