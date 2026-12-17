<p align="right">
    <b> <img src="https://img.shields.io/badge/Supported%20Platforms-Windows%20%7C%20macOS%20%7C%20Linux-green" title="Supported Platforms"/> </b> <br>
    <b> <img src="https://img.shields.io/badge/license-GPL-blue" title="license-GPL"/> </b> <br> <br>
</p>



### About
**MVStudio** is a lightweight, easy-to-use, and integrated SfM (Structure from Motion) and MVS (Multi-View Stereo) solution. It is intended for learning/researching 3D computer vision.

You give MVStudio a set of images of one object or one place. MVStudio finds the camera of each image, then builds a dense point cloud with color. The SfM implementation was taken from Noah's earlier version of [bundler](https://github.com/snavely/bundler_sfm), and the MVS implementation was from Yasu's [CMVS](https://www.di.ens.fr/cmvs/).

The user interface uses [ImGui](https://github.com/ocornut/imgui); the data structures and the rendering use [Easy3D](https://github.com/LiangliangNan/Easy3D). Both are in the `code/3rd_party` folder.

<p align="center"> 
     <img src="mvstudio.png" width="600"> 
</p>

---

### What the program does

The reconstruction has three steps. They run in this order, and a step button is disabled until the step before it is done:

1. **Image matching** — SIFT key points in every image (SiftGPU), then matching between the images.
2. **Sparse reconstruction** — incremental SfM with bundle adjustment. It estimates the camera of each image, the focal length and the radial distortion, and the 3D points. The points appear in the window.
3. **Dense reconstruction** — PMVS builds patches from the cameras of the sparse step, and the dense cloud replaces the sparse points. The checkbox **_Dense at half resolution_** makes this step about four times faster and gives coarser points. The default is the full resolution.

**The window**
- A toolbar: New, Open, Save, the three steps, Fit, Snapshot, About.
- A side panel: the list of images (Add, Use, Ignore, Remove), the checkbox **_Dense at half resolution_**, the point settings (point size, number of points), and the log.
- A status bar: the message of the last action and the progress bar of a running step.

**The project folder**
A project is one file `<name>.mvsproj`. MVStudio builds the other paths from the folder of that file:

```
<project folder>/
  <name>.mvsproj
  <images>
  keys/    list_focal.txt, match_table.txt, one .key file for each image
  sfm/     bundle.out and bundle.ply (the cameras and the sparse points)
  pmvs/    the inputs of PMVS (txt/, visualize/, list.rd.txt, bundle.rd.out, vis.dat,
           pmvs_options.txt) and the results in models/ (dense.ply)
```

The project file keeps the path and the ignore flag of each image, and the resolution choice of the dense step. Only files with the extension `.jpg` or `.JPG` go into a project.

**Run without the interface**
`MVStudio path/to/project.mvsproj` opens the window, runs the three steps of that project, then closes the window. This mode is useful for a long job or for a script.

**The log**
- The log panel shows the result of each step and of each action, and keeps the last part of the log.
- The file `MVStudio.log` gets the same text and the long text of the SfM and PMVS code. The program writes it in the folder where it starts and adds to it at each run; each run starts with a line that holds the date and the time.

---

### Pre-built Binaries

Prebuilt executables (for **macOS**, **Linux**, and **Windows**) can be downloaded [here](https://github.com/LiangliangNan/MVStudio/releases).

The macOS package is signed ad hoc, not notarized: it has no Apple Developer ID. On the
first start, macOS may say that it cannot check the app. Allow it in **System Settings >
Privacy & Security** (Open Anyway). If macOS says that the app is damaged, remove the
quarantine mark once:

    xattr -cr /Applications/MVStudio.app

### Build from Source

All third-party libraries are in the `code/3rd_party` folder. You need:

- [CMake](https://cmake.org/download/) 3.12 or newer;
- a compiler that supports `>= C++17`;
- a graphics card with OpenGL 3.2 or newer.

On macOS the build targets macOS 15 or newer.

The short way, on Linux and macOS:

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

On Windows, use `x64` and the Visual Studio generator:

```
cmake -S . -B build -G "Visual Studio 17 2022" -A x64
cmake --build build --config Release
```

You can also open the `CMakeLists.txt` in the root folder with an IDE such as [CLion](https://www.jetbrains.com/clion/) and build there.

The program is written to `build/bin`:
- Linux: `build/bin/MVStudio`
- Windows: `build/bin/Release/MVStudio.exe`
- macOS: `build/bin/MVStudio.app`

The build copies the folder `code/MVStudio/Resources` next to the executable as `resources`. The program loads its icons and its shaders from that folder, so keep it next to the executable.

Don't have any experience with C/C++ programming? Have a look at [How to build MVStudio step by step](./HowToBuild.md).

---

### How to use MVStudio

* **Create a project**
  - Click **_New_** in the toolbar, choose the name and the folder of the project file, and save it. MVStudio creates the folders of the results next to that file.
  - Click **_Add_** in the side panel and choose the folder with the images. A project needs at least three images.

* **Reconstruction**
  - Click the first step button in the middle of the toolbar. Its tooltip says "Image matching (SIFT)". It is enabled when the project has at least three images that are not ignored.
  - Click the second step button ("Sparse reconstruction (SfM)"). It is enabled when the matching is done. The sparse points appear in the window.
  - Click the third step button ("Dense reconstruction (PMVS)"). It is enabled when the sparse step is done. The dense cloud replaces the sparse points.
  - To make the dense step faster, select **_Dense at half resolution_** in the side panel before you click it. The choice is saved in the project file.

* **The image list**
  - A click on a row only selects that image; it does not move the camera.
  - **_Use_** and **_Ignore_** set the flag of the selected image. An ignored image is skipped by the three steps.
  - **_Remove_** takes the selected image out of the project.
  - A change of the images clears the result of the steps, so the step buttons are disabled until the steps run again.

* **The view**
  - Drag with the left mouse button to rotate, drag with the right button to pan, and use the wheel to zoom. A click on the scene sets the pivot point, and the view turns around that point.
  - During the sparse step, the view moves to the camera of the first image that sees points, when the first points appear. It keeps that pose while the step adds more cameras and points, and the far plane follows the cloud, so no point is clipped.
  - The camera of each placed image is drawn as a wireframe.
  - **_Fit_** shows the whole point cloud.
  - **_Snapshot_** saves the window as an image, with the panel in it.
  - `Ctrl+O` opens a `.ply` point cloud in the window, and `Ctrl+S` saves the point cloud that the window shows. The **_Save_** button of the toolbar saves the project file, not the cloud.

### Sample data

The folder `data` has three sets of images:
- `data/ET`: 9 images of a small toy;
- `data/castle`: 11 images of the Chateau de Sceaux (copyright 2012 Pierre MOULON);
- `data/kermit`: 11 images of a small toy.

To try the program, click **_New_** and save a project file in one of these folders, then add the images of that folder.

---

### Package a Release build

The script `code/MVStudio/deploy/package_mvstudio.py` makes a package that runs without the build folder:

```
python3 code/MVStudio/deploy/package_mvstudio.py --build-dir build --output dist/MVStudio-macos --dmg
python3 code/MVStudio/deploy/package_mvstudio.py --build-dir build --output dist/MVStudio-linux
python code/MVStudio/deploy/package_mvstudio.py --build-dir build --config Release --output dist/MVStudio-windows
```

The workflow `.github/workflows/cmake-build.yml` builds the project on Windows, Ubuntu and macOS, and makes the package for each system. It runs on every push and pull request, and it can be started by hand.

---

### License
MVStudio is free software; you can redistribute it and/or modify it under the terms of the
GNU General Public License as published by the Free Software Foundation; either version 3
of the License or (at your option) any later version. The full text of the license can be
found in the accompanying 'LICENSE' file.


Should you have any questions, comments, or suggestions, please contact me at _liangliang.nan@gmail.com_

---

**_Liangliang Nan_**

https://3d.bk.tudelft.nl/liangliang/

December 2026

Copyright (C) 2014
