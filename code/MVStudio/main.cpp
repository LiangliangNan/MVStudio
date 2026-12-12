/** \cond LICENSE
 * Copyright (C) 2017 Liangliang Nan <liangliang.nan@gmail.com>
 * https://3d.bk.tudelft.nl/liangliang/
 *
 * This file is part of MVStudio.
 \endcond */

#include <cstdlib>
#include <ctime>
#include <exception>
#include <iostream>

#include "mvs_viewer.h"


int main(int argc, char** argv) {
    // Seed with a constant, not with the clock, so every run starts in the same state.
    srand(1);

    int result = EXIT_SUCCESS;
    try {
        MvsViewer viewer;

        // One argument: run the whole reconstruction of this project, then close.
        if (argc > 1)
            viewer.run_project(argv[1]);

        viewer.run();
    }
    catch (const std::exception& e) {
        std::cerr << "MVStudio failed to start: " << e.what() << std::endl;
        result = EXIT_FAILURE;
    }

    return result;
}
