if (NOT COMMAND CPMAddPackage)
    set (_cpm_version 0.43.2)
    set (_cpm_file "${CMAKE_BINARY_DIR}/cmake/CPM_${_cpm_version}.cmake")
    set (_cpm_hash 49a3bef91ceb65bb66d57255e12d1ffd22abc2f6408fa9fe4534c544a2f232aa)
    if (NOT EXISTS "${_cpm_file}")
        file (DOWNLOAD "https://github.com/cpm-cmake/CPM.cmake/releases/download/v${_cpm_version}/CPM.cmake"
              "${_cpm_file}.tmp" EXPECTED_HASH "SHA256=${_cpm_hash}" TLS_VERIFY ON)
        file (RENAME "${_cpm_file}.tmp" "${_cpm_file}")
    endif ()
    include ("${_cpm_file}")
endif ()

CPMAddPackage (NAME SeqAn3
               GITHUB_REPOSITORY seqan/seqan3
               GIT_TAG abcad130a70b86f2286ed0d80ef7bf3de3fc1e39
               DOWNLOAD_ONLY YES)
set (PAIRWISE_ALIGNER_SEQAN3_SOURCE_DIR "${SeqAn3_SOURCE_DIR}")
