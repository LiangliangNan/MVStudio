#
# This file was genared by ./proj2cmake and will be overwritten on it's next run!
# Please put all configurations in the cmake_conf/*.cmake files.
#

INCLUDE("pmvs.cmake")

ADD_LIBRARY(3rd_cmvs-pmvs STATIC
            ${3rd_cmvs-pmvs_SRC})

TARGET_LINK_LIBRARIES(3rd_cmvs-pmvs
        3rd_nlopt
        3rd_jpeg
)



set(NLOPT_INCLUDE_DIR ${MVSTUDIO_THIRD_PARTY}/nlopt/src/api ${MVSTUDIO_BUILD_DIR}/3rd_party/nlopt/src/api)

# The PMVS headers are included as <pmvs/...>, so the parent directory is public.
target_include_directories(3rd_cmvs-pmvs PUBLIC
        ${CMAKE_CURRENT_LIST_DIR}
        ${NLOPT_INCLUDE_DIR}
        )

target_include_directories(3rd_cmvs-pmvs PRIVATE
        ${CMAKE_CURRENT_LIST_DIR}/pmvs
        ${CMAKE_CURRENT_LIST_DIR}/image
        ${CMAKE_CURRENT_LIST_DIR}/numeric
        ${MVSTUDIO_THIRD_PARTY}/cimg
        ${MVSTUDIO_THIRD_PARTY}/jpeg
        ${MVSTUDIO_BUILD_DIR}/3rd_party/jpeg
        ${MVSTUDIO_THIRD_PARTY}/eigen
        )

set_target_properties(3rd_cmvs-pmvs PROPERTIES FOLDER "3rd_party")

# The upstream sources use sprintf(), and they include CImg, which shifts negative values
# and calls memcpy with non-trivial types. Changing that code is not our job, so these
# warnings are turned off for this target only. All the other targets keep the full set.
if (CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
    target_compile_options(3rd_cmvs-pmvs PRIVATE
            -Wno-deprecated-declarations
            -Wno-shift-negative-value
            )
endif ()
if (CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    target_compile_options(3rd_cmvs-pmvs PRIVATE -Wno-nontrivial-memcall)
endif ()
