# CMake package file for the copy of Eigen in 3rd_party/eigen.
#
# Eigen ships such a file in its install tree only. The project uses the headers in place, so
# this file gives CMake the same target and variables. Ceres Solver calls
# find_package(Eigen3 3.3 REQUIRED) and links Eigen3::Eigen.

if (NOT TARGET Eigen3::Eigen)
    add_library(Eigen3::Eigen INTERFACE IMPORTED)
    set_target_properties(Eigen3::Eigen PROPERTIES
            INTERFACE_INCLUDE_DIRECTORIES "${CMAKE_CURRENT_LIST_DIR}/..")
endif ()

set(EIGEN3_FOUND TRUE)
set(EIGEN3_INCLUDE_DIR "${CMAKE_CURRENT_LIST_DIR}/..")
set(EIGEN3_INCLUDE_DIRS "${EIGEN3_INCLUDE_DIR}")
set(EIGEN3_DEFINITIONS "")
set(EIGEN3_VERSION_STRING "3.3.90")
set(EIGEN3_VERSION "3.3.90")
set(Eigen3_VERSION "3.3.90")
