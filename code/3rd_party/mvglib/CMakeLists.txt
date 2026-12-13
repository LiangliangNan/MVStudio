get_filename_component(PROJECT_NAME ${CMAKE_CURRENT_SOURCE_DIR} NAME)
set(TARGET_NAME 3rd_${PROJECT_NAME})
project(${TARGET_NAME})

set(${TARGET_NAME}_HEADERS
        5point.h
        fmatrix.h
        homography.h
        horn.h
        matrix_driver.h
        poly1.h
        poly3.h
        qsort.h
        svd.h
        triangulate.h
        )

set(${TARGET_NAME}_SOURCES
        5point.cpp
        fmatrix.cpp
        homography.cpp
        horn.cpp
        lm.cpp
        matrix_driver.c
        matrix_driver.cpp
        poly1.cpp
        poly3.cpp
        qsort.cpp
        svd.cpp
        triangulate.cpp
        )


add_library(${TARGET_NAME} STATIC ${${TARGET_NAME}_SOURCES} ${${TARGET_NAME}_HEADERS})

# The headers use the geometry types of Easy3D. 'lm.cpp' runs the Levenberg-Marquardt
# problems of this folder with Ceres Solver.
target_link_libraries(${TARGET_NAME} PUBLIC 3rd_easy3d ceres)
target_include_directories(${TARGET_NAME} PUBLIC ${CMAKE_CURRENT_LIST_DIR})
target_include_directories(${TARGET_NAME} PRIVATE ${MVSTUDIO_THIRD_PARTY}/eigen)

set_target_properties(${TARGET_NAME} PROPERTIES FOLDER "3rd_party")
