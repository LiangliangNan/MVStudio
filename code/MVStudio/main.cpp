/** \cond LICENSE
 * Copyright (C) 2017 Liangliang Nan <liangliang.nan@gmail.com>
 * https://3d.bk.tudelft.nl/liangliang/
 *
 * This file is part of MVStudio.
 \endcond */

/**
 * @file main.cpp
 * @brief The entry point of MVStudio.
 *
 * @details The program has two modes:
 *      - no argument: it opens the window and waits for the user;
 *      - one argument: it runs the whole reconstruction of that project file, then closes.
 *      The window and the interface live in MvsViewer. This file only creates the viewer,
 *      starts it and reports a failure.
 */

#include <cstdlib>
#include <ctime>
#include <exception>
#include <iostream>

#include "mvs_viewer.h"


/**
 * @brief Creates the viewer and runs it.
 * @param argc The number of arguments, as main() receives them.
 * @param argv The arguments. argv[1], when it exists, is the path of a project file.
 * @return EXIT_SUCCESS, or EXIT_FAILURE when the viewer cannot start.
 */
int main(int argc, char** argv) {
    // Seed with a constant, not with the clock, so every run starts in the same state.
    // The reconstruction uses rand() (RANSAC), so a fixed seed makes a result repeatable.
    srand(1);

    int result = EXIT_SUCCESS;
    try {
        // The viewer holds the window, the interface and the project.
        MvsViewer viewer;

        // One argument: run the whole reconstruction of this project, then close.
        // The steps start later, when the OpenGL context exists (see MvsViewer::run()).
        if (argc > 1)
            viewer.run_project(argv[1]);

        // Opens the window and runs the event loop until the window closes.
        viewer.run();
    }
    catch (const std::exception& e) {
        std::cerr << "MVStudio failed to start: " << e.what() << std::endl;
        result = EXIT_FAILURE;
    }

    return result;
}
