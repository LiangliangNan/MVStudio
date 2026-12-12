/* Routines for computing epipolar geometry */

#ifndef _SFM_EPIPOLAR_H_
#define _SFM_EPIPOLAR_H_


#include "keys.h"
#include <vector>


namespace sfm {


	/*
	 * Estimate an E-matrix from a given set of point matches.
	 *
	 * An essential matrix E tells where a point of the first image can appear in
	 * the second image (and the reverse): x2^T * E * x1 = 0 for normalized
	 * coordinates. It encodes the relative rotation and the direction of the shift
	 * between the two cameras, but not the scale.
	 *
	 * f1 and f2 are the focal lengths in pixels. The function divides the keys by
	 * them, so the work happens in normalized coordinates, where E is valid. The
	 * residual threshold is divided by the square of the mean focal length, because
	 * the distances change by that factor.
	 *
	 * E: output, 3 x 3 row-major, in normalized coordinates.
	 * F: output, 3 x 3 row-major, the same relation in pixels: F = K2^-T * E * K1^-1.
	 *
	 * Returns the inlier indices (into matches).
	 */
	std::vector<int> estimate_e_matrix(
		const std::vector<Keypoint> &k1,
		const std::vector<Keypoint> &k2,
		const std::vector<KeypointMatch>& matches,
		int num_trials, double threshold,
		double f1, double f2,
		double *E, double *F
		);

	/*
	 * Estimate an F-matrix from a given set of point matches.
	 *
	 * The fundamental matrix F gives the epipolar line in the second image:
	 * x2^T * F * x1 = 0, in pixels. The code runs RANSAC on the matches
	 * (estimate_fmatrix_ransac_matches), collects the inliers by the Sampson
	 * distance, and refits F on them. For the non-essential case the refit uses a
	 * nonlinear least-squares step (refine_fmatrix_nonlinear_matches).
	 *
	 * essential: true asks for the 8-point algorithm on normalized coordinates
	 * (the E case above); false asks for the pixel F-matrix plus the refinement.
	 *
	 * num_trials: number of RANSAC trials. threshold: inlier distance, in the
	 * units of the input keys (pixels or normalized). F: in and out, 3 x 3,
	 * row-major; the input value is the initial guess for the refinement.
	 *
	 * Returns the inlier indices. The list is empty when there are fewer than 20
	 * matches, which is too few for a stable estimate.
	 */
	std::vector<int> estimate_f_Matrix(
		const std::vector<Keypoint> &k1,
		const std::vector<Keypoint> &k2,
		const std::vector<KeypointMatch>& matches,
		int num_trials, double threshold,
		double *F, bool essential = false
		);

	/*
	 * Estimate relative pose from a given set of point matches.
	 *
	 * The five-point method solves for the rotation and the shift direction between
	 * two calibrated cameras from five matches. The code runs it inside RANSAC and
	 * keeps the model with the most inliers (compute_pose_ransac in 3rd_party/mvglib).
	 *
	 * K1, K2: intrinsic matrices of the two cameras, 3 x 3, row-major.
	 * R: output, 3 x 3 row-major, rotation from the first camera to the second.
	 * t: output, 3 values, shift from the first camera to the second, unit length.
	 * The scale of the shift is not known from two views.
	 *
	 * Returns the number of inliers, or 0 when no pose is found.
	 */
	int estimate_pose_5_point(
		const std::vector<Keypoint> &k1,
		const std::vector<Keypoint> &k2,
		const std::vector<KeypointMatch>& matches,
		int num_trials, double threshold,
		double *K1, double *K2,
		double *R, double *t
		);


}


#endif /* _SFM_EPIPOLAR_H_ */
