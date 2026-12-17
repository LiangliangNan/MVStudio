#ifndef SFM_CAMERA_H
#define SFM_CAMERA_H

/*
 * The camera model of the SfM library. It follows the Bundler conventions:
 *  - A world point p lands in the camera frame as q = R * p + t.
 *  - R is a 3x3 rotation in row-major order, world to camera.
 *  - The camera looks along -Z. A point is in front of the camera when q.z < 0.
 *  - The image coordinates are u = f * q.x / (-q.z) and v = f * q.y / (-q.z),
 *    measured from the image centre, with y up.
 *  - The camera centre is C = -R^T * t.
 *  - The radial distortion multiplies the normalized point by
 *    1 + k0 * r^2 + k1 * r^4, where r is the distance of the normalized point
 *    to the centre.
 *
 * Units: focal length in pixels, angles in radians, 3D points in the unit of the
 * reconstruction (it is not metric), image sizes in pixels.
 */

#include <easy3d/core/types.h>


namespace sfm {

	/* Number of parameters of one camera in the bundle adjuster: 3 for the translation,
	 * 3 for the rotation update, 1 for the focal length and 2 for the radial distortion. */
	constexpr int NUM_CAMERA_PARAMS = 9;

	/* Degree of the polynomial that inverts the radial distortion. */
	constexpr int POLY_INVERSE_DEGREE = 6;

	/* One camera, as the bundle adjuster sees it. All members start at zero,
	 * except the two solver scales, which start at 1. */
	struct camera_params_t {
		double R[9] = { 0 };		// rotation, world to camera, row-major
		double t[3] = { 0 };		// camera centre in the bundle solver; q = R * p + t in bundle files
		double f = 0;				// focal length in pixels
		double k[2] = { 0 };		// radial distortion: factor 1 + k0*r^2 + k1*r^4
		double k_inv[POLY_INVERSE_DEGREE] = { 0 };	// polynomial that undoes k, fitted by invert_distortion()
		char constrained[NUM_CAMERA_PARAMS] = { 0 };	// 1 when the parameter is held near its constraint
		double constraints[NUM_CAMERA_PARAMS] = { 0 };	// target value of each constrained parameter
		double weights[NUM_CAMERA_PARAMS] = { 0 };		// weight of each constrained parameter
		double K_known[9] = { 0 };	// intrinsics from a calibration file, row-major 3x3
		double k_known[5] = { 0 };	// distortion terms of the known intrinsics (fisheye model)
		char known_intrinsics = 0;	// 1 when K_known holds the intrinsics of the camera
		double f_scale = 1.0;		// scale of the focal length inside the solver
		double k_scale = 1.0;		// scale of the distortion terms inside the solver
	};

	/* Writes the 3x3 intrinsic matrix K in row-major order. K holds the focal length on
	 * its diagonal and zeros elsewhere. When the camera has known intrinsics, K_known is
	 * copied instead. */
	void get_intrinsics(const camera_params_t &camera, double *K);

	/* Returns the angle between two rays, in radians. p and q are pixel coordinates in
	 * the first and the second image. A small angle means that the point is far away and
	 * is badly conditioned. */
	double compute_ray_angle(easy3d::dvec2 p, easy3d::dvec2 q,
		const camera_params_t &cam1, const camera_params_t &cam2);

	/* Returns true when the point lies in front of the camera. It expects t to hold the
	 * camera centre (the bundle file convention), so it subtracts t before the rotation. */
	bool check_cheirality(easy3d::dvec3 p, const camera_params_t &camera);

	/* Undoes the radial distortion of one normalized image point. p is (x/f, y/f) of a
	 * distorted pixel. It uses the fitted polynomial k_inv. */
	easy3d::dvec2 undistort_normalized_point(easy3d::dvec2 p, const camera_params_t &camera);

	/* Fits a polynomial that inverts a radial distortion model. n_in is the number of
	 * terms of the forward model k_in, n_out the number of terms of the inverse k_out.
	 * The fit samples the radius from r0 to r1 and solves the least squares problem. */
	void invert_distortion(int n_in, int n_out, double r0, double r1,
		double *k_in, double *k_out);

}

#endif // SFM_CAMERA_H
