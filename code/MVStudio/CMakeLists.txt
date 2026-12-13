get_filename_component(PROJECT_NAME ${CMAKE_CURRENT_SOURCE_DIR} NAME)
project(${PROJECT_NAME})

# The structure-from-motion library of the sparse step. It links Easy3D, Ceres Solver and
# the geometry helpers, and its target is 'sfm'.
add_subdirectory(sfm)

set(${PROJECT_NAME}_HEADERS
    dense_reconstruction.h
    icons.h
    image_matching.h
    mvs_viewer.h
    project.h
    sparse_reconstruction.h
    )

set(${PROJECT_NAME}_SOURCES
    dense_reconstruction.cpp
    icons.cpp
    image_matching.cpp
    main.cpp
    mvs_viewer.cpp
    mvs_viewer_ui.cpp
    project.cpp
    sparse_reconstruction.cpp
    )

if (APPLE)
    set(${PROJECT_NAME}_ICON ${CMAKE_CURRENT_SOURCE_DIR}/Resources/MVStudio.icns)
    set_source_files_properties(${${PROJECT_NAME}_ICON} PROPERTIES MACOSX_PACKAGE_LOCATION "Resources")

    add_executable(${PROJECT_NAME} MACOSX_BUNDLE ${${PROJECT_NAME}_ICON}
        ${${PROJECT_NAME}_HEADERS} ${${PROJECT_NAME}_SOURCES})

    set_target_properties(${PROJECT_NAME} PROPERTIES
            INSTALL_RPATH "@executable_path/../Frameworks"
            MACOSX_BUNDLE_BUNDLE_NAME ${PROJECT_NAME}
            MACOSX_BUNDLE_INFO_PLIST "${CMAKE_CURRENT_SOURCE_DIR}/Mac/MVStudio.plist"
            MACOSX_BUNDLE_ICON_FILE "MVStudio.icns"
            MACOSX_BUNDLE_GUI_IDENTIFIER "MVStudio"
            )
else ()
    if (WIN32)
        # The icon of the program, in the simple way of the Mapple example of Easy3D:
        # the resource script lies next to the icon and the build compiles it in.
        enable_language(RC)
        set(${PROJECT_NAME}_RC ${CMAKE_CURRENT_SOURCE_DIR}/Resources/MVStudio.rc)
    endif ()

    add_executable(${PROJECT_NAME} ${${PROJECT_NAME}_HEADERS} ${${PROJECT_NAME}_SOURCES} ${${PROJECT_NAME}_RC})
endif ()


set_target_properties(${PROJECT_NAME} PROPERTIES FOLDER "MVStudio")

target_include_directories(${PROJECT_NAME} PRIVATE ${MVSTUDIO_INCLUDE_DIR})

# The reconstruction code links Easy3D (the data structures, the readers and the rendering),
# the SfM library and the SIFT feature detector.
# nlopt and mvglib arrive with the PMVS and SfM libraries.
target_link_libraries(${PROJECT_NAME}
        3rd_imgui
        3rd_sift_gpu
        3rd_cmvs-pmvs
        sfm
        )

# The shaders and the icons are loaded at run time from the folder 'resources' next to the
# executable.
add_custom_command(TARGET ${PROJECT_NAME} POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_directory
        ${CMAKE_CURRENT_SOURCE_DIR}/Resources
        $<TARGET_FILE_DIR:${PROJECT_NAME}>/resources
        COMMENT "Copying the shaders and the icons next to the executable")
