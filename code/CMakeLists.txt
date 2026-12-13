cmake_minimum_required(VERSION 3.12)

if (APPLE)
    set(CMAKE_OSX_DEPLOYMENT_TARGET "15.0" CACHE STRING "Minimum OS X deployment version" FORCE)
    message(STATUS "Minimum OS X deployment version: ${CMAKE_OSX_DEPLOYMENT_TARGET}")
endif ()

# The project uses C++17. Ceres Solver needs it, and Easy3D and the other libraries build
# with it too.
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# MSVC warns about the C functions that it calls unsafe, for example getenv(). The calls of
# this project are correct, so turn the warning C4996 off.
if (MSVC)
    add_compile_definitions(_CRT_SECURE_NO_WARNINGS)
endif ()

set_property(GLOBAL PROPERTY USE_FOLDERS ON)

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)

### Configuration
set(MVSTUDIO_CODE_DIR      ${CMAKE_CURRENT_LIST_DIR})
set(MVSTUDIO_INCLUDE_DIR   ${CMAKE_CURRENT_LIST_DIR})
set(MVSTUDIO_BUILD_DIR     ${CMAKE_CURRENT_BINARY_DIR})
set(MVSTUDIO_THIRD_PARTY   ${MVSTUDIO_CODE_DIR}/3rd_party)

### third party libraries
add_subdirectory(3rd_party)

### MVStudio application
add_subdirectory(MVStudio)
