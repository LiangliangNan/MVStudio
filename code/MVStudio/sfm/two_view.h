#ifndef SFM_TWO_VIEW_H
#define SFM_TWO_VIEW_H

/*
 * Two-view geometry: the fundamental matrix, the relative pose and the homography
 * between two images, each estimated with RANSAC on the key matches.
 */

#include "features.h"

#include <vector>


namespace sfm {

	/*
	 * Estimate the fundamental matrix F from a set of matches.
	 *
	 * The code runs RANSAC on the matches, collects the inliers by the Sampson
	 * distance, refits F on them with a nonlinear least-squares step, and counts
	 * the inliers again.
	 *
	 * num_trials: number of RANSAC trials. threshold: inlier distance in pixels.
	 * F: output, 3 x 3 row-major.
	 * Returns the inlier indices (into matches). The list is empty when there are
	 * fewer than 20 matches.
	 */
	std::vector<int> estimate_fundamental_matrix(
		const std::vector<Keypoint> &k1,
		const std::vector<Keypoint> &k2,
		const std::vector<KeypointMatch>& matches,
		int num_trials, double threshold,
		double *F);

	/*
	 * Estimate the relative pose of two calibrated cameras from their matches.
	 *
	 * The five-point method runs inside RANSAC and keeps the pose with the most
	 * inliers. K1, K2: intrinsic matrices, 3 x 3 row-major. R: output, rotation
	 * from the first camera to the second. t: output, shift direction from the
	 * first camera to the second, unit length. Returns the number of inliers.
	 */
	int estimate_relative_pose(
		const std::vector<Keypoint> &k1,
		const std::vector<Keypoint> &k2,
		const std::vector<KeypointMatch>& matches,
		int num_trials, double threshold,
		double *K1, double *K2,
		double *R, double *t);

	/*
	 * Estimate a homography between two sets of key points with RANSAC.
	 *
	 * A trial takes 4 matches, solves the model on them, and counts the matches
	 * that agree with the model (a reprojection distance under RANSACthresh pixels).
	 * The best model is refitted on all its inliers with a least-squares step.
	 *
	 * Mout: output, 3 x 3 row-major.
	 * Returns the inlier indices (into matches); empty when there are fewer than
	 * 4 matches.
	 */
	std::vector<int> estimate_homography(
		const std::vector<Keypoint> &k1,
		const std::vector<Keypoint> &k2,
		const std::vector<KeypointMatch> &matches,
		int nRANSAC, double RANSACthresh,
		double *Mout);

}

#endif // SFM_TWO_VIEW_H
