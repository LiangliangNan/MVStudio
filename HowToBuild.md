This is a step by step "How To" for those who have no experience with C/C++ programming to build MVStudio.

NOTE: There are usually many options to set up a development environment on each operating system. What is proposed here is not the only option, but I try to minimize your effort. Besides, you may skip some of the steps if they have been properly set up already.

**Step #1. Install a C/C++ compiler, CMake and the system libraries.**

MVStudio needs a compiler that supports C++17, CMake 3.12 or newer, and OpenGL 3.2 or newer on the machine that runs it. All the other libraries (Ceres Solver, ImGui, Easy3D, GLFW, SiftGPU, PMVS and so on) are in the `code/3rd_party` folder.

 - For Windows users, install [Microsoft Visual Studio](https://visualstudio.microsoft.com/) (NOT Visual Studio Code) and [CMake](https://cmake.org/download/). In the installer of Visual Studio, select the workload "Desktop development with C++". Build for `x64`.

 - For Mac users, install Xcode from the Apple's App Store, and [CMake](https://cmake.org/download/). The build makes an application for macOS 15 or newer.

 - For Linux users, install the compiler, CMake and the headers of OpenGL and X11 with a few commands:
   - Debian, Ubuntu and their variants:
     ```
     sudo apt-get update
     sudo apt-get install build-essential cmake xorg-dev libglu1-mesa-dev mesa-utils
     ```
   - Fedora, Red Hat, CentOS and their variants:
     ```
     sudo yum groupinstall 'Development Tools'
     sudo yum install cmake mesa-libGL-devel mesa-libGLU-devel libXrandr-devel libXinerama-devel libXcursor-devel libXi-devel
     ```

Qt is not needed.

**Step #2. Build the software.** Choose **ONE** of the following (or whatever you are familiar with):

 - Option 1: Use any IDE that can directly handle CMakeLists files to open the `CMakeLists.txt` in the root directory of the software. Then you should have obtained a usable project and just build. I recommend using [CLion](https://www.jetbrains.com/clion/).

 - Option 2: Use CMake to generate project files for your IDE. Then load the project to your IDE and build.

 - Option 3: Use CMake from the command line. Run these commands in the root directory of MVStudio (the one that holds `CMakeLists.txt`):
   ```
   cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
   cmake --build build -j
   ```
   On Windows, name the generator and the platform (use the `x64` platform):
   ```
   cmake -S . -B build -G "Visual Studio 17 2022" -A x64
   cmake --build build --config Release
   ```

The first build takes several minutes, because it also builds Easy3D, GLFW, ImGui, SiftGPU and PMVS.

**Step #3. Run the software.**

The build puts the program in `build/bin`:

 - Linux: `build/bin/MVStudio`
 - Windows: `build/bin/Release/MVStudio.exe`
 - macOS: `build/bin/MVStudio.app`

The build also copies the folder `code/MVStudio/Resources` next to the program as `resources`. The icons and the shaders are loaded from that folder, so do not move the program away from it.

To try a reconstruction:
1. Click **_New_**, choose a folder, and save a project file.
2. Click **_Add_** and choose a folder with at least three images, for example `data/ET`.
3. Click the three step buttons in this order: image matching, sparse reconstruction, dense reconstruction.

The program writes its log to `MVStudio.log` in the folder where it starts. To run the three steps of one project without using the buttons, give the project file as an argument:

```
build/bin/MVStudio path/to/your/project.mvsproj
```

The window opens, runs the steps, and closes when they are done.

For more details, see [How to Build a CMake-Based Project](https://preshing.com/20170511/how-to-build-a-cmake-based-project/).
