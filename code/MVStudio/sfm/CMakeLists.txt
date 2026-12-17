get_filename_component(PROJECT_NAME ${CMAKE_CURRENT_SOURCE_DIR} NAME)
project(${PROJECT_NAME})


set(${PROJECT_NAME}_HEADERS
        bundle_adjustment.h
        camera.h
        features.h
        match_table.h
        progress.h
        reconstruction_utils.h
        sfm.h
        sfm_option.h
        sfm_util.h
        two_view.h
        types.h
        )

set(${PROJECT_NAME}_SOURCES
        bundle_adjustment.cpp
        camera.cpp
        features.cpp
        match_table.cpp
        reconstruction_utils.cpp
        sfm.cpp
        sfm_bundle.cpp
        sfm_io.cpp
        sfm_option.cpp
        sfm_pairwise.cpp
        sfm_reconstruction.cpp
        sfm_util.cpp
        two_view.cpp
        )


add_library(${PROJECT_NAME} STATIC ${${PROJECT_NAME}_SOURCES} ${${PROJECT_NAME}_HEADERS} )

target_include_directories(${PROJECT_NAME} PRIVATE ${MVSTUDIO_INCLUDE_DIR})

# Ceres Solver runs both the sparse bundle adjustment and the small camera refinement.
target_link_libraries(${PROJECT_NAME}
        ceres
        3rd_easy3d
        3rd_mvglib
)

set_target_properties(${PROJECT_NAME} PROPERTIES FOLDER "MVStudio")
