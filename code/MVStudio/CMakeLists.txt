get_filename_component(PROJECT_NAME ${CMAKE_CURRENT_SOURCE_DIR} NAME)
project(${PROJECT_NAME})

set(${PROJECT_NAME}_HEADERS
    icons.h
    mvs_viewer.h
    )

set(${PROJECT_NAME}_SOURCES
    icons.cpp
    main.cpp
    mvs_viewer.cpp
    mvs_viewer_ui.cpp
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
        set(${PROJECT_NAME}_RC ${CMAKE_CURRENT_SOURCE_DIR}/Resources/MVStudio.rc)
        set_source_files_properties(${${PROJECT_NAME}_RC} PROPERTIES
                COMPILE_DEFINITIONS MVSTUDIO_RESOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/Resources")
    endif ()

    add_executable(${PROJECT_NAME} ${${PROJECT_NAME}_HEADERS} ${${PROJECT_NAME}_SOURCES} ${${PROJECT_NAME}_RC})
endif ()


set_target_properties(${PROJECT_NAME} PROPERTIES FOLDER "MVStudio")

# 'algo' brings Easy3D (the data structures, the readers and the rendering) along.
target_link_libraries(${PROJECT_NAME} algo 3rd_imgui)

# The shaders and the icons are loaded at run time from the folder 'resources' next to the
# executable.
add_custom_command(TARGET ${PROJECT_NAME} POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_directory
        ${CMAKE_CURRENT_SOURCE_DIR}/Resources
        $<TARGET_FILE_DIR:${PROJECT_NAME}>/resources
        COMMENT "Copying the shaders and the icons next to the executable")
