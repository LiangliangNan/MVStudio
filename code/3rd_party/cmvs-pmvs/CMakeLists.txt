#
# This file was genared by ./proj2cmake and will be overwritten on it's next run!
# Please put all configurations in the cmake_conf/*.cmake files.
#

INCLUDE("pmvs.cmake")

ADD_LIBRARY(3rd_cmvs-pmvs STATIC
            ${3rd_cmvs-pmvs_SRC})

TARGET_LINK_LIBRARIES(3rd_cmvs-pmvs
        3rd_nlopt
        3rd_tinycthread
        3rd_easy3d
)



set(TINYCTHREAD_INCLUDE_DIR ${MVSTUDIO_THIRD_PARTY}/tinycthread)
set(NLOPT_INCLUDE_DIR ${MVSTUDIO_THIRD_PARTY}/nlopt/src/api ${MVSTUDIO_BUILD_DIR}/3rd_party/nlopt/src/api)

target_include_directories(3rd_cmvs-pmvs PRIVATE
        ${TINYCTHREAD_INCLUDE_DIR}
        ${NLOPT_INCLUDE_DIR}
        ${MVSTUDIO_THIRD_PARTY}/eigen
        )

set_target_properties(3rd_cmvs-pmvs PROPERTIES FOLDER "3rd_party")