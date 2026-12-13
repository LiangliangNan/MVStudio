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

# Ceres Solver: the nonlinear least-squares solver of the sparse and the camera steps.
# It uses the Eigen copy of this folder, so no other linear algebra library is needed.
# miniglog gives it a logger, and the sparse Schur solver uses the Eigen sparse Cholesky.
set(BUILD_TESTING OFF CACHE BOOL "" FORCE)
set(BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
set(BUILD_BENCHMARKS OFF CACHE BOOL "" FORCE)
set(BUILD_DOCUMENTATION OFF CACHE BOOL "" FORCE)
set(PROVIDE_UNINSTALL_TARGET OFF CACHE BOOL "" FORCE)
set(MINIGLOG ON CACHE BOOL "" FORCE)
set(GFLAGS OFF CACHE BOOL "" FORCE)
set(SUITESPARSE OFF CACHE BOOL "" FORCE)
set(CXSPARSE OFF CACHE BOOL "" FORCE)
set(ACCELERATESPARSE OFF CACHE BOOL "" FORCE)
set(USE_CUDA OFF CACHE BOOL "" FORCE)
set(LAPACK OFF CACHE BOOL "" FORCE)
set(EIGENSPARSE ON CACHE BOOL "" FORCE)
set(EIGENMETIS OFF CACHE BOOL "" FORCE)
set(Eigen3_DIR ${MVSTUDIO_THIRD_PARTY}/eigen/cmake CACHE PATH "" FORCE)
add_subdirectory(ceres)
set_target_properties(ceres PROPERTIES FOLDER "3rd_party")

# nlopt: the bounded local optimizer of the PMVS patch expansion. Ceres has no derivative-free
# optimizer, so this one stays.
add_subdirectory(nlopt)

# The dependencies of the upstream CMVS-PMVS sources. (The photos are read and written
# with the stb headers instead of CImg and libjpeg.)
add_subdirectory(cmvs-pmvs)
add_subdirectory(SiftGPU)

# mvglib: multiple view geometry helpers (triangulation, 5-point, homography, ...)
add_subdirectory(mvglib)

# Easy3D: the data structures and the viewer. One target, 3rd_easy3d.
add_subdirectory(easy3d)
