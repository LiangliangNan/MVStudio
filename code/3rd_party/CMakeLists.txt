### third party libraries
# Each module puts its targets in the folder "3rd_party" of the IDE, see its CMakeLists.txt.
#
# Easy3D and ImGui use GLEW and GLFW for the window and the rendering, so those come first.

add_subdirectory(glew)

# GLFW: the window and the OpenGL context of the viewer
set(GLFW_BUILD_DOCS OFF CACHE BOOL "" FORCE)
set(GLFW_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(GLFW_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
set(GLFW_INSTALL OFF CACHE BOOL "" FORCE)
add_subdirectory(glfw)

add_subdirectory(rply)
add_subdirectory(imgui)

# The numerical libraries of the reconstruction.
add_subdirectory(cminpack)
add_subdirectory(nlopt)
add_subdirectory(sba)

# The dependencies of the upstream CMVS-PMVS sources. (The photos are read and written
# with the stb headers instead of CImg and libjpeg.)
add_subdirectory(cmvs-pmvs)
add_subdirectory(SiftGPU)

# mvglib: multiple view geometry helpers (triangulation, 5-point, homography, ...)
add_subdirectory(mvglib)

# Easy3D: the data structures and the viewer. One target, 3rd_easy3d.
add_subdirectory(easy3d)
