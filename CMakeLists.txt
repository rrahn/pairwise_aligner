cmake_minimum_required (VERSION 3.14)
project (pairwise_aligner LANGUAGES CXX)

find_package (pairwise_aligner REQUIRED CONFIG PATHS "${CMAKE_CURRENT_SOURCE_DIR}/build_system" NO_DEFAULT_PATH)
