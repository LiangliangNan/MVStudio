#ifndef SFM_BUNDLE_ADJUSTMENT_H
#define SFM_BUNDLE_ADJUSTMENT_H

/*
 * Bundle adjustment with Ceres Solver.
 *
 * Two problems live behind this interface:
 *  - bundle_adjustment(): the sparse problem with all cameras and all points.
 *  - camera_refine(): a small dense problem that refines one camera with fixed
 *    points. It is used when an image is added.
 *
 * Conventions of the camera parameters (camera_params_t):
 *  - R is the world-to-camera rotation, 3 x 3 row-major;
 *  - t is the world-to-camera shift (q = R * p + t), or the camera centre when
 *    explicit_camera_centers is set;
 *  - f is the focal length in pixels;
 *  - k[0], k[1] are the two radial distortion terms.
 * The camera looks along -Z, so a point in front of the camera has a negative
 * z in camera coordinates. Image coordinates have the origin at the image centre
 * and y up.
 */

#include "camera.h"
#include <easy3d/core/types.h>
#include <vector>


namespace sfm {

	/*
	 * Projects one point with one camera and a radial distortion model.
	 *
	 * init: the camera (only the known intrinsics and k_scale are used).
	 * K: the intrinsic matrix, 3 x 3 row-major; K[0] is the focal length.
	 * k: the two distortion coefficients.
	 * R: the rotation to use.
	 * dt: translation of this step (or the camera centre).
	 * b: the 3D point, in the world frame.
	 * p: output, 2 values: the pixel position, origin at the image centre.
	 * undistort: non-zero applies the forward polynomial
	 *   p = p * (1 + k0 * r^2 + k1 * r^4), r in units of 1 / f.
	 * explicit_camera_centers: non-zero when dt is the camera centre.
	 */
	void sfm_project_rd(camera_params_t *init, double *K, double *k,
		double *R, double *dt, double *b, double *p,
		int undistort, int explicit_camera_centers);

	/*
	 * Projects one point with the final camera parameters (no step correction).
	 * pt is the 3D point. undistort = 1 applies the distortion. Returns the pixel
	 * position with the origin at the image centre.
	 */
	easy3d::dvec2 sfm_project_final(const camera_params_t *params, easy3d::dvec3 pt,
		int explicit_camera_centers, int undistort);

	/*
	 * Runs the bundle adjustment on all cameras and all points.
	 *
	 * num_pts: number of 3D points.
	 * num_cameras: number of cameras.
	 * ncons: number of leading cameras that stay fixed (the gauge).
	 * vmask: num_pts * num_cameras bytes. vmask[i * num_cameras + j] is not zero
	 *   when point i is visible in camera j.
	 * projections: 2 values per visible pair, in the order that vmask gives.
	 * est_focal_length: 1 to refine the focal lengths, 0 to keep them.
	 * undistort: 1 to refine the two distortion terms of each camera.
	 * explicit_camera_centers: see sfm_project_rd().
	 * init_camera_params: in and out; the cameras start from these values and
	 *   receive the result. The constraint arrays are read when use_constraints is 1.
	 * init_pts: in and out; the 3D points.
	 * use_constraints: 1 to apply the camera constraints.
	 * fix_points: 1 to refine the cameras only.
	 * eps2: stopping tolerance of the solver.
	 */
	void bundle_adjustment(int num_pts, int num_cameras, int ncons,
		std::vector<char> &vmask,
		std::vector<double> &projections,
		int est_focal_length,
		int undistort,
		int explicit_camera_centers,
		std::vector<camera_params_t> &init_camera_params,
		std::vector<easy3d::dvec3> &init_pts,
		int use_constraints,
		int fix_points,
		double eps2);

	/*
	 * Refine the position of a single camera.
	 *
	 * points: the 3D points (world frame).
	 * projs: the observed positions of those points in this image, in pixels,
	 *   with the origin at the image centre.
	 * params: in and out; the camera. The focal length and the distortion terms
	 *   are refined when the flags ask for it.
	 * adjust_focal: 1 to refine the focal length, 0 to keep it.
	 * estimate_distortion: 1 to refine k[0] and k[1].
	 */
	void camera_refine(
		const std::vector<easy3d::dvec3> &points,
		const std::vector<easy3d::dvec2> &projs,
		camera_params_t &params, int adjust_focal,
		int estimate_distortion);

}

#endif // SFM_BUNDLE_ADJUSTMENT_H
