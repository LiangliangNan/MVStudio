#ifndef _SFM_UTIL_H_
#define _SFM_UTIL_H_


#include "camera.h"
#include <easy3d/core/types.h>

#include <vector>


namespace sfm {

	/*
	 * Bundle adjustment: the joint refinement of the cameras and the 3D points.
	 *
	 * Two Ceres Solver problems live behind this interface:
	 *  - bundle_adjustment(): the sparse problem with all cameras and all points.
	 *    It uses the dense Schur complement of Ceres.
	 *  - camera_refine(): a small dense problem that refines one camera with fixed
	 *    points. It is used when an image is added.
	 *
	 * Conventions of the camera parameters (camera_params_t):
	 *  - R is the world-to-camera rotation, 3 x 3 row-major;
	 *  - t is the world-to-camera shift, so the camera centre is -R^T * t;
	 *  - f is the focal length in pixels;
	 *  - k[0], k[1] are the two radial distortion terms.
	 * The projection of a point b is p = K * (R * b + t), and then p = p / p.z.
	 * The camera looks along -Z, so a point in front of the camera has a negative
	 * z in camera coordinates.
	 */

	/*
	 * Compute an updated rotation matrix given the initial rotation (R)
	 * and the correction (w).
	 *
	 * w is a rotation vector (axis times angle, in radians) that comes from the
	 * solver. The function builds the small rotation with the Rodrigues formula and
	 * multiplies it by R. The result goes to Rnew.
	 */
	void rot_update(double *R, double *w, double *Rnew);

	/*
	 * Projects one point with one camera.
	 *
	 * init: the camera, for the distortion terms only.
	 * K: the intrinsic matrix, 3 x 3 row-major; K[0] and K[4] are the focal length.
	 * w: rotation correction of this step (3 values, radians); it can be all zero.
	 * dt: translation of this step (3 values).
	 * b: the 3D point, in the world frame.
	 * p: output, 2 values: the pixel position, with the origin at the image centre.
	 * explicit_camera_centers: 1 when t is the shift of the camera centre (see the
	 *   callers); 0 when t is the standard world-to-camera shift.
	 *
	 * The function applies the distortion and the projection; see sfm_project_rd().
	 */
	void sfm_project(camera_params_t *init, double *K,
		double *w, double *dt, double *b, double *p,
		int explicit_camera_centers);

	/*
	 * Projects one point with one camera and a radial distortion model.
	 *
	 * Same arguments as sfm_project(), plus:
	 * k: the two distortion terms to apply.
	 * R: the rotation to use. The caller passes R updated by rot_update() (or the
	 *   camera rotation when there is no correction).
	 * undistort: 1 applies k, 0 skips the distortion.
	 *
	 * The model is x' = x * (1 + k0 * r^2 + k1 * r^4), where x is (X/Z, Y/Z) and
	 * r is the length of x. The result is multiplied by the focal length.
	 */
	void sfm_project_rd(camera_params_t *init, double *K, double *k,
		double *R, double *dt, double *b, double *p,
		int undistort, int explicit_camera_centers);

	/*
	 * Projects one point with the final camera parameters (no step correction).
	 *
	 * pt is the 3D point. undistort = 1 applies the distortion. Returns the pixel
	 * position with the origin at the image centre, as a 2D vector.
	 */
	easy3d::dvec2 sfm_project_final(camera_params_t *params, easy3d::dvec3 pt,
		int explicit_camera_centers, int undistort);

	/*
	 * Runs the bundle adjustment on all cameras and all points.
	 *
	 * num_pts: number of 3D points.
	 * num_cameras: number of cameras.
	 * ncons: index of the camera that is held fixed (its pose does not change). It
	 *   removes the free gauge of the problem.
	 * vmask: num_pts * num_cameras bytes. vmask[i * num_cameras + j] is not zero
	 *   when point i is visible in camera j. The array is in column-major layout over
	 *   points, that is, one row of num_cameras bytes per point.
	 * projections: 2 values per visible pair, in the order that vmask gives.
	 * est_focal_length: 1 to refine the focal lengths, 0 to keep them.
	 * const_focal_length: 1 to use one focal length for all cameras (not refined).
	 * undistort: 1 to refine the two distortion terms of each camera.
	 * explicit_camera_centers: see sfm_project().
	 * init_camera_params: in and out; the cameras start from these values and
	 *   receive the result. The constraint arrays (constrained, constraints,
	 *   weights) are read when use_constraints is 1.
	 * init_pts: in and out; the 3D points.
	 * use_constraints: 1 to apply the camera constraints (for example the soft
	 *   constraint that keeps the focal length near its first value).
	 * use_point_constraints: 1 to keep some points near a given position.
	 * points_constraints: the wanted position of every point (used when the flag is 1).
	 * point_constraint_weight: weight of the point constraints.
	 * fix_points: 1 to refine the cameras only.
	 * eps2: stopping tolerance of the solver.
	 * Vout, Sout, Uout, Wout: optional outputs for a later use (the singular
	 *   values and vectors of the normal equations). They can be null.
	 *
	 * The function raises the focal scale internally and writes the result back in
	 * the same units. It returns nothing; the result is in init_camera_params and
	 * init_pts.
	 */
	void bundle_adjustment(int num_pts, int num_cameras, int ncons,
		char *vmask,
		double *projections,
		int est_focal_length,
		int const_focal_length,
		int undistort,
		int explicit_camera_centers,
		camera_params_t *init_camera_params,
		easy3d::dvec3 *init_pts,
		int use_constraints,
		int use_point_constraints,
		easy3d::dvec3 *points_constraints,
		double point_constraint_weight,
		int fix_points,
		double eps2,
		double *Vout,
		double *Sout,
		double *Uout, double *Wout);


	/*
	 * Refine the position of a single camera.
	 *
	 * num_points: number of points that the camera sees.
	 * points: the 3D points (world frame), num_points values.
	 * projs: the observed positions of those points in this image, in pixels, with
	 *   the origin at the image centre.
	 * params: in and out; the camera. The focal length and the distortion terms are
	 *   refined when the flags ask for it.
	 * adjust_focal: 1 to refine the focal length, 0 to keep it.
	 * estimate_distortion: 1 to refine k[0] and k[1].
	 *
	 * The solver minimizes the sum of the squared reprojection distances. The
	 * focal constraint of the camera is used when it is set: the focal length then
	 * stays near constraints[6], with weights[6] as its strength.
	 */
	void camera_refine(int num_points, easy3d::dvec3 *points, easy3d::dvec2 *projs,
		camera_params_t *params, int adjust_focal,
		int estimate_distortion);
}










// functions that should be put somewhere else
#include "image_data.h"
namespace sfm {
	/*
	 * Fills the camera of an image from its first knowledge: the initial focal
	 * length of the image list, the known intrinsics when there are any, and the
	 * size of the image. The pose (R, t) is left as it is.
	 */
	void initialize_camera_parameters(const ImageData &data, camera_params_t &camera);

	/*
	 * Refines one camera on the points it sees, and drops the points that reproject
	 * too far.
	 *
	 * data: the image (for the size and the constraints).
	 * num_points: number of candidate points.
	 * points, projs: the 3D points and their observed positions in this image.
	 * pt_idxs: the key index of each point in this image.
	 * camera: in and out; the camera to refine.
	 * error_out: output, the mean reprojection error after the refinement.
	 * adjust_focal, estimate_distortion: as in camera_refine().
	 * remove_outliers: 1 to drop the points over the error threshold.
	 * min_proj_error_threshold, max_proj_error_threshold: bounds in pixels for the
	 *   outlier threshold.
	 *
	 * Returns the indices (into points) of the points that stay.
	 */
	std::vector<int> refine_camera_parameters(const ImageData &data,
		int num_points,
		easy3d::dvec3 *points, easy3d::dvec2 *projs,
		int *pt_idxs, camera_params_t *camera,
		double *error_out,
		bool adjust_focal,
		bool remove_outliers,
		//                                         bool optimize_for_fisheye,
		bool estimate_distortion,
		double min_proj_error_threshold,
		double max_proj_error_threshold
		);

	/*
	 * Fix the signs of the intrinsic matrix.
	 *
	 * A projection matrix P = K * [R | t] is defined up to a sign. When the third
	 * row of R points backwards, the decomposition of P gives a camera that looks
	 * the wrong way. This function flips the signs so that K[8] is positive and the
	 * camera looks along -Z. P, K, R, t are changed in place.
	 */
	/* Use a 180 rotation to fix up the intrinsic matrix */
	void fix_intrinsics(double *P, double *K, double *R, double *t);

	/*
	 * Finds the pose of a new camera from points with known 3D positions, and
	 * separates the good matches from the bad ones.
	 *
	 * points_solve: the 3D points. projs_solve: their observed positions in the new
	 * image. idxs_solve: the key index of each point.
	 * K, R, t: in and out; the intrinsic matrix and the pose.
	 * image_width, image_height: the size of the image in pixels. The pose with
	 *   the estimated principal point is used only when that point is close to the
	 *   centre of the image (see find_and_verify_camera() in the .cpp file).
	 * proj_estimation_threshold: inlier distance in pixels for the first test.
	 * proj_estimation_threshold_weak: larger distance for the weak inlier set.
	 * inliers, inliers_weak, outliers: output index lists.
	 *
	 * Returns true when a valid pose is found (enough inliers, points in front of
	 * the camera).
	 */
	bool find_and_verify_camera(int num_points, easy3d::dvec3 *points_solve, easy3d::dvec2 *projs_solve,
		int *idxs_solve,
		double *K, double *R, double *t,
		int image_width, int image_height,
		double proj_estimation_threshold,
		double proj_estimation_threshold_weak,
		std::vector<int> &inliers,
		std::vector<int> &inliers_weak,
		std::vector<int> &outliers);

	/*
	 * Triangulate two points.
	 *
	 * p and q are the observed positions of the point in the two images (pixels,
	 * origin at the image centre). c1 and c2 are the two cameras.
	 *
	 * proj_error: output, the sum of the two reprojection distances, in pixels.
	 * in_front: output, true when the point is in front of both cameras.
	 * angle: output, the angle between the two rays, in radians. A small angle
	 *   means an unstable depth.
	 * explicit_camera_centers: as in sfm_project().
	 *
	 * Returns the 3D point in the world frame. The result is meaningless when
	 * in_front is false.
	 */
	/* Triangulate two points */
	easy3d::dvec3 triangulate(easy3d::dvec2 p, easy3d::dvec2 q,
		camera_params_t c1, camera_params_t c2,
		double &proj_error, bool &in_front, double &angle,
		bool explicit_camera_centers);
}
#endif
