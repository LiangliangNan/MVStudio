#include <cstring>
#include "epipolar.h"

#include "../../3rd_party/mvglib/5point.h"
#include <easy3d/core/types.h>
#include "../../3rd_party/mvglib/matrix_driver.h"

#include "../../3rd_party/mvglib/fmatrix.h"

#include <cassert>



/*
 * Epipolar geometry of an image pair.
 *
 * The goal is a relation between the two projections of a 3D point:
 *   x2^T * F * x1 = 0   (pixels, two uncalibrated cameras)
 *   x2^T * E * x1 = 0   (normalized coordinates, two calibrated cameras)
 *
 * The heavy solvers live in 3rd_party/mvglib (5point, fmatrix, matrix_driver).
 * This file normalizes the input, calls them, and converts the result.
 */
namespace sfm {

	/*
	 * Estimate an E-matrix from a given set of point matches.
	 *
	 * Step 1: divide the key coordinates by the focal lengths f1 and f2, so the
	 * points are in normalized coordinates (the unit of x is (pixel / f)).
	 * Step 2: call estimate_f_Matrix() with essential = true (the 8-point algorithm
	 * in normalized coordinates). The residual threshold must be scaled too: a
	 * distance in pixels is a distance in normalized units times the focal length,
	 * so the square of the scale maps the squared distance. The code uses the mean
	 * focal length as that scale.
	 * Step 3: build F = K2^-T * E * K1^-1. Here K = diag(f, f, 1), so the inverse is
	 * diag(1/f, 1/f, 1); the code multiplies E on the left and on the right by it.
	 *
	 * E: output, 3 x 3 row-major, normalized coordinates.
	 * F: output, 3 x 3 row-major, pixels.
	 * Returns the inlier indices (into matches).
	 */
	/* Estimate an E-matrix from a given set of point matches */
	std::vector<int> estimate_e_matrix(const std::vector<Keypoint> &k1,
		const std::vector<Keypoint> &k2,
		const std::vector<KeypointMatch>& matches,
		int num_trials, double threshold,
		double f1, double f2,
		double *E, double *F)
	{
		int num_keys1 = (int)k1.size();
		int num_keys2 = (int)k2.size();

		std::vector<Keypoint> k1_norm, k2_norm;
		k1_norm.resize(num_keys1);
		k2_norm.resize(num_keys2);

		for (int i = 0; i < num_keys1; i++) {
			Keypoint k;
			k.x = float(k1[i].x / f1);
			k.y = float(k1[i].y / f1);
			k1_norm[i] = k;
		}

		for (int i = 0; i < num_keys2; i++) {
			Keypoint k;
			k.x = float(k2[i].x / f2);
			k.y = float(k2[i].y / f2);
			k2_norm[i] = k;
		}

		// The mean focal length maps pixel distances to normalized distances.
		double scale = 0.5 * (f1 + f2);

		std::vector<int> inliers =
			estimate_f_Matrix(k1_norm, k2_norm, matches, num_trials, threshold / (scale * scale), E, true);

		double K1_inv[9] = { 1.0 / f1, 0.0, 0.0,
			0.0, 1.0 / f1, 0.0,
			0.0, 0.0, 1.0 };
		double K2_inv[9] = { 1.0 / f2, 0.0, 0.0,
			0.0, 1.0 / f2, 0.0,
			0.0, 0.0, 1.0 };

		// E in normalized coordinates, F in pixels: F = K2^-T * E * K1^-1.
		// K1^-1 = diag(1/f1, 1/f1, 1) and K2^-1 = diag(1/f2, 1/f2, 1).
		double tmp[9];
		matrix_product(3, 3, 3, 3, K1_inv, E, tmp);
		matrix_product(3, 3, 3, 3, K2_inv, tmp, F);

		return inliers;
	}


	/*
	 * Estimate an F-matrix from a given set of point matches.
	 *
	 * Step 1: build the homogeneous point arrays (x, y, 1).
	 * Step 2: RANSAC over the matches (estimate_fmatrix_ransac_matches in
	 * 3rd_party/mvglib). The solver uses the 8-point algorithm on a minimal sample
	 * and keeps the model with the most inliers; 0.95 is the wanted probability of
	 * a clean sample.
	 * Step 3: collect the inliers with the Sampson distance (fmatrix_compute_residual),
	 * which measures the distance to the epipolar line in pixels.
	 * Step 4: for the pixel case, refit F on the inliers with a nonlinear
	 * least-squares step (refine_fmatrix_nonlinear_matches). For the essential case
	 * the RANSAC result is kept.
	 * Step 5: count the inliers again after the fit, because the refined model can
	 * accept or drop matches.
	 *
	 * Returns the inlier indices (into matches); empty when there are fewer than 20
	 * matches.
	 */
	/* Estimate an F-matrix from a given set of point matches */
	std::vector<int> estimate_f_Matrix(
		const std::vector<Keypoint> &k1,
		const std::vector<Keypoint> &k2,
		const std::vector<KeypointMatch>& matches,
		int num_trials, double threshold,
		double *F, bool essential
		)
	{
		int num_pts = (int)matches.size();

		/* num_pts should be greater than a threshold. A smaller set cannot hold a
		 * stable estimate, so the function returns no inliers. */
		if (num_pts < 20) {
			std::vector<int> inliers;
			return inliers;
		}

		easy3d::dvec3* k1_pts = new easy3d::dvec3[num_pts]();
		easy3d::dvec3* k2_pts = new easy3d::dvec3[num_pts]();

		easy3d::dvec3* k1_pts_in = new easy3d::dvec3[num_pts]();
		easy3d::dvec3* k2_pts_in = new easy3d::dvec3[num_pts]();

		for (int i = 0; i < num_pts; i++) {
			int idx1 = matches[i].key_idx1;
			int idx2 = matches[i].key_idx2;

			assert(idx1 < (int)k1.size());
			assert(idx2 < (int)k2.size());

			k1_pts[i] = easy3d::dvec3(k1[idx1].x, k1[idx1].y, 1.0);
			k2_pts[i] = easy3d::dvec3(k2[idx2].x, k2[idx2].y, 1.0);
		}

		// num_trials: number of RANSAC trials. threshold: inlier distance in the
		// units of the keys. 0.95: wanted probability of a clean sample. The last
		// flag selects the essential case.
		estimate_fmatrix_ransac_matches(
			num_pts, k2_pts, k1_pts, num_trials, threshold, 0.95, (essential ? 1 : 0), F
			);

		/* Find the inliers. fmatrix_compute_residual gives the Sampson distance of a
		 * match, in pixels. It is the distance from the point to the epipolar line of
		 * the other image, so it is small for a correct pair. */
		std::vector<int> inliers;

		for (int i = 0; i < num_pts; i++) {
			double dist = fmatrix_compute_residual(F, k2_pts[i], k1_pts[i]);
			if (dist < threshold) {
				inliers.push_back(i);
			}
		}

		/* Re-estimate using inliers */
		int num_inliers = (int)inliers.size();

		for (int i = 0; i < num_inliers; i++) {
			k1_pts_in[i] = k1_pts[inliers[i]]; // v3_new(k1[idx1]->m_x, k1[idx1]->m_y, 1.0);
			k2_pts_in[i] = k2_pts[inliers[i]]; // v3_new(k2[idx2]->m_x, k2[idx2]->m_y, 1.0);
		}

		// Keep the RANSAC result as the start of the refinement.
		double F0[9];
		memcpy(F0, F, sizeof(double) * 9);

		if (!essential) {
			/* Refine using NLLS */
			for (int i = 0; i < num_inliers; i++) {
				k1_pts_in[i] = k1_pts[inliers[i]];
				k2_pts_in[i] = k2_pts[inliers[i]];
			}

			// Nonlinear least squares on the inliers only; F0 is the start value.
			refine_fmatrix_nonlinear_matches(
				num_inliers, k2_pts_in, k1_pts_in, F0, F
				);
		}
		else {
			memcpy(F, F0, sizeof(double) * 9);
		}

		inliers.clear();
		for (int i = 0; i < num_pts; i++) {
			double dist = fmatrix_compute_residual(F, k2_pts[i], k1_pts[i]);
			if (dist < threshold) {
				inliers.push_back(i);
			}
		}
		num_inliers = (int)inliers.size();

		delete[] k1_pts;
		delete[] k2_pts;
		delete[] k1_pts_in;
		delete[] k2_pts_in;

		return inliers;
	}


	/*
	 * Estimate relative pose from a given set of point matches.
	 *
	 * The points go to compute_pose_ransac (3rd_party/mvglib/5point), which runs the
	 * five-point method inside RANSAC: five matches give up to ten possible poses,
	 * and the function keeps the pose with the most inliers.
	 *
	 * K1, K2: intrinsic matrices, 3 x 3, row-major.
	 * R: output, 3 x 3 row-major, rotation from camera 1 to camera 2.
	 * t: output, 3 values, shift direction from camera 1 to camera 2, unit length.
	 * The scale of t is unknown from two views.
	 *
	 * Returns the number of inliers.
	 */
	/* Estimate relative pose from a given set of point matches */
	int estimate_pose_5_point(
		const std::vector<Keypoint> &k1,
		const std::vector<Keypoint> &k2,
		const std::vector<KeypointMatch>& matches,
		int num_trials, double threshold,
		double *K1, double *K2,
		double *R, double *t
		)
	{
		int num_pts = (int)matches.size();

		easy3d::dvec2* k1_pts = new easy3d::dvec2[num_pts]();
		easy3d::dvec2* k2_pts = new easy3d::dvec2[num_pts]();

		for (int i = 0; i < num_pts; i++) {
			int idx1 = matches[i].key_idx1;
			int idx2 = matches[i].key_idx2;

			k1_pts[i] = easy3d::dvec2(k1[idx1].x, k1[idx1].y);
			k2_pts[i] = easy3d::dvec2(k2[idx2].x, k2[idx2].y);
		}

		int num_inliers = compute_pose_ransac(
			num_pts, k1_pts, k2_pts, K1, K2, threshold, num_trials, R, t
			);

		delete[] k1_pts;
		delete[] k2_pts;

		return num_inliers;
	}


}