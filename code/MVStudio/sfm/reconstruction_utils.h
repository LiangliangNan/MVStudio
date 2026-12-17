#ifndef SFM_RECONSTRUCTION_UTILS_H
#define SFM_RECONSTRUCTION_UTILS_H

/*
 * Camera and point helpers of the incremental reconstruction: camera
 * initialisation, camera refinement, pose estimation from 2D-3D pairs, and
 * two-view triangulation.
 */

#include "camera.h"
#include "features.h"

#include <easy3d/core/types.h>
#include <vector>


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
	 * num_points: number of candidate points.
	 * points, projs: the 3D points and their observed positions in this image.
	 * camera: in and out; the camera to refine.
	 * adjust_focal, estimate_distortion: as in camera_refine().
	 * remove_outliers: true to drop the points over the error threshold.
	 * min_proj_error_threshold, max_proj_error_threshold: bounds in pixels for the
	 *   outlier threshold.
	 * Returns the indices (into points) of the points that stay.
	 */
	std::vector<int> refine_camera_parameters(
		int num_points,
		easy3d::dvec3 *points, easy3d::dvec2 *projs,
		camera_params_t *camera,
		bool adjust_focal,
		bool remove_outliers,
		bool estimate_distortion,
		double min_proj_error_threshold,
		double max_proj_error_threshold);

	/*
	 * Finds the pose of a new camera from points with known 3D positions, and
	 * separates the good matches from the bad ones.
	 *
	 * points_solve: the 3D points. projs_solve: their observed positions in the new
	 * image.
	 * K, R, t: output; the intrinsic matrix and the pose.
	 * image_width, image_height: the size of the image in pixels.
	 * proj_estimation_threshold: inlier distance in pixels for the first test.
	 * proj_estimation_threshold_weak: larger distance for the weak inlier set.
	 * inliers, inliers_weak, outliers: output index lists.
	 * Returns true when a valid pose is found.
	 */
	bool find_and_verify_camera(int num_points, easy3d::dvec3 *points_solve, easy3d::dvec2 *projs_solve,
		double *K, double *R, double *t,
		int image_width, int image_height,
		double proj_estimation_threshold,
		double proj_estimation_threshold_weak,
		std::vector<int> &inliers,
		std::vector<int> &inliers_weak,
		std::vector<int> &outliers);

	/*
	 * Triangulates a point from two views.
	 *
	 * p and q are the observed positions of the point in the two images (pixels,
	 * origin at the image centre). c1 and c2 are the two cameras.
	 * proj_error: output, the reprojection error in pixels.
	 * in_front: output, true when the point is in front of both cameras.
	 * angle: output, the angle between the two rays, in radians.
	 * The cameras hold their centres in t.
	 * Returns the 3D point in the world frame.
	 */
	easy3d::dvec3 triangulate(easy3d::dvec2 p, easy3d::dvec2 q,
		camera_params_t c1, camera_params_t c2,
		double &proj_error, bool &in_front, double &angle);

}

#endif // SFM_RECONSTRUCTION_UTILS_H
