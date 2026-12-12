get_filename_component(PROJECT_NAME ${CMAKE_CURRENT_SOURCE_DIR} NAME)
project(${PROJECT_NAME})


set(${PROJECT_NAME}_HEADERS
        dense_reconstruction.h
        image_matching.h
        project.h
        sparse_reconstruction.h
        )

set(${PROJECT_NAME}_SOURCES
        dense_reconstruction.cpp
        image_matching.cpp
        project.cpp
        sparse_reconstruction.cpp
        )


add_library(${PROJECT_NAME} STATIC ${${PROJECT_NAME}_SOURCES} ${${PROJECT_NAME}_HEADERS} )

target_include_directories(${PROJECT_NAME} PRIVATE ${MVSTUDIO_INCLUDE_DIR})

target_link_libraries(${PROJECT_NAME}
        3rd_nlopt
        3rd_sift_gpu
        3rd_cmvs-pmvs
        3rd_mvglib
        sfm
        )

set_target_properties(${PROJECT_NAME} PROPERTIES FOLDER "libs")