# -----------------------------------------------------------------------------------------------------
# Copyright (c) 2006-2021, Knut Reinert & Freie Universität Berlin
# Copyright (c) 2016-2021, Knut Reinert & MPI für molekulare Genetik
# This file may be used, modified and/or redistributed under the terms of the 3-clause BSD-License
# shipped with this file and also available at: https://github.com/rrahn/pairwise_aligner/blob/master/LICENSE.md
# -----------------------------------------------------------------------------------------------------

cmake_minimum_required (VERSION 3.10)

option (HEADER_FILE_ABSOLUTE "")
option (HEADER_FILE_INCLUDE "")
option (HEADER_TARGET_SOURCE "")
option (HEADER_TEST_NAME_SAFE "")
option (HEADER_COMPONENT "")
option (HEADER_SUB_TEST "")

file (WRITE "${HEADER_TARGET_SOURCE}" "")

if (HEADER_SUB_TEST STREQUAL "no-self-include")
    file (READ "${HEADER_FILE_ABSOLUTE}" header_content)
    string (REPLACE "#pragma once" "" header_content "${header_content}")
    file (APPEND "${HEADER_TARGET_SOURCE}" "${header_content}\n")
else ()
    file (APPEND "${HEADER_TARGET_SOURCE}"
          "#include <${HEADER_FILE_INCLUDE}>\n"
          "#include <${HEADER_FILE_INCLUDE}>\n")
endif ()

file (APPEND "${HEADER_TARGET_SOURCE}"
      "#include <gtest/gtest.h>\n"
      "#include <benchmark/benchmark.h>\n"
      "TEST(${HEADER_TEST_NAME_SAFE}) {}\n")
