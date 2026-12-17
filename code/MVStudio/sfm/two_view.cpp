#include "two_view.h"

#include <easy3d/core/types.h>

#include "../../3rd_party/mvglib/5point.h"
#include "../../3rd_party/mvglib/fmatrix.h"
#include "../../3rd_party/mvglib/homography.h"
#include "../../3rd_party/mvglib/matrix_driver.h"

#include <cassert>
#include <cmath>
#include <cstdlib>
#include <cstring>


namespace sfm {

	std::vector<int> estimate_fundamental_matrix(
		const std::vector<Keypoint> &k1,
		const std::vector<Keypoint> &k2,
		const std::vector<KeypointMatch>& matches,
		int num_trials, double threshold,
		double *F)
	{
		const int num_pts = (int)matches.size();

		/* A smaller set cannot hold a stable estimate. */
		if (num_pts < 20)
			return std::vector<int>();

		std::vector<easy3d::dvec3> k1_pts(num_pts);
		std::vector<easy3d::dvec3> k2_pts(num_pts);

		for (int i = 0; i < num_pts; i++) {
			const int idx1 = matches[i].key_idx1;
			const int idx2 = matches[i].key_idx2;

			assert(idx1 < (int)k1.size());
			assert(idx2 < (int)k2.size());

			k1_pts[i] = easy3d::dvec3(k1[idx1].x, k1[idx1].y, 1.0);
			k2_pts[i] = easy3d::dvec3(k2[idx2].x, k2[idx2].y, 1.0);
		}

		// num_trials: number of RANSAC trials. threshold: inlier distance in pixels.
		// 0.95: wanted probability of a clean sample. The last flag selects the
		// essential case (0: pixel coordinates).
		estimate_fmatrix_ransac_matches(
			num_pts, k2_pts.data(), k1_pts.data(), num_trials, threshold, 0.95, 0, F);

		/* Find the inliers. fmatrix_compute_residual gives the Sampson distance of a
		 * match, in pixels. */
		std::vector<int> inliers;
		for (int i = 0; i < num_pts; i++) {
			double dist = fmatrix_compute_residual(F, k2_pts[i], k1_pts[i]);
			if (dist < threshold)
				inliers.push_back(i);
		}

		/* Re-estimate using inliers */
		const int num_inliers = (int)inliers.size();
		std::vector<easy3d::dvec3> k1_pts_in(num_inliers);
		std::vector<easy3d::dvec3> k2_pts_in(num_inliers);
		for (int i = 0; i < num_inliers; i++) {
			k1_pts_in[i] = k1_pts[inliers[i]];
			k2_pts_in[i] = k2_pts[inliers[i]];
		}

		// Keep the RANSAC result as the start of the refinement.
		double F0[9];
		memcpy(F0, F, sizeof(double) * 9);

		refine_fmatrix_nonlinear_matches(
			num_inliers, k2_pts_in.data(), k1_pts_in.data(), F0, F);

		inliers.clear();
		for (int i = 0; i < num_pts; i++) {
			double dist = fmatrix_compute_residual(F, k2_pts[i], k1_pts[i]);
			if (dist < threshold)
				inliers.push_back(i);
		}

		return inliers;
	}


	int estimate_relative_pose(
		const std::vector<Keypoint> &k1,
		const std::vector<Keypoint> &k2,
		const std::vector<KeypointMatch>& matches,
		int num_trials, double threshold,
		double *K1, double *K2,
		double *R, double *t)
	{
		const int num_pts = (int)matches.size();

		std::vector<easy3d::dvec2> k1_pts(num_pts);
		std::vector<easy3d::dvec2> k2_pts(num_pts);

		for (int i = 0; i < num_pts; i++) {
			const int idx1 = matches[i].key_idx1;
			const int idx2 = matches[i].key_idx2;

			k1_pts[i] = easy3d::dvec2(k1[idx1].x, k1[idx1].y);
			k2_pts[i] = easy3d::dvec2(k2[idx2].x, k2[idx2].y);
		}

		return compute_pose_ransac(
			num_pts, k1_pts.data(), k2_pts.data(), K1, K2, threshold, num_trials, R, t);
	}


	/* Counts the matches that agree with the model M. For every match, the point of
	 * image 1 goes through M and is divided by the third coordinate. The distance to
	 * the matched point of image 2 must be at most thresh pixels. */
	static int count_inliers(const std::vector<Keypoint> &k1,
		const std::vector<Keypoint> &k2,
		const std::vector<KeypointMatch> &matches,
		const double *M, double thresh, std::vector<int> &inliers)
	{
		inliers.clear();
		int count = 0;

		for (unsigned int i = 0; i < matches.size(); i++) {
			double p[3];
			p[0] = k1[matches[i].key_idx1].x;
			p[1] = k1[matches[i].key_idx1].y;
			p[2] = 1.0;

			double q[3];
			matrix_product(3, 3, 3, 1, M, p, q);

			double qx = q[0] / q[2];
			double qy = q[1] / q[2];

			double dx = qx - k2[matches[i].key_idx2].x;
			double dy = qy - k2[matches[i].key_idx2].y;

			double dist = sqrt(dx * dx + dy * dy);

			if (dist <= thresh) {
				count++;
				inliers.push_back(i);
			}
		}

		return count;
	}


	/* Refits the homography M on a given set of inliers. */
	static void refine_homography(const std::vector<Keypoint> &k1,
		const std::vector<Keypoint> &k2,
		const std::vector<KeypointMatch> &matches,
		const std::vector<int> &inliers, double *M)
	{
		const int num_inliers = (int)inliers.size();
		std::vector<easy3d::dvec3> r_pts(num_inliers);
		std::vector<easy3d::dvec3> l_pts(num_inliers);

		for (int i = 0; i < num_inliers; i++) {
			const int idx1 = matches[inliers[i]].key_idx1;
			const int idx2 = matches[inliers[i]].key_idx2;

			l_pts[i] = easy3d::dvec3(k1[idx1].x, k1[idx1].y, 1.0);
			r_pts[i] = easy3d::dvec3(k2[idx2].x, k2[idx2].y, 1.0);
		}

		// The last argument 1 means: refine the model with a least-squares step.
		align_homography(num_inliers, r_pts.data(), l_pts.data(), M, 1);
	}


	std::vector<int> estimate_homography(
		const std::vector<Keypoint> &k1,
		const std::vector<Keypoint> &k2,
		const std::vector<KeypointMatch> &matches,
		int nRANSAC, double RANSACthresh,
		double *Mout)
	{
		// A homography needs 4 points: 8 equations for 8 unknowns.
		const int min_matches = 4;

		const int num_matches = (int)matches.size();
		if (num_matches < min_matches) {
			printf("Cannot estimate homography\n");
			return std::vector<int>();
		}

		std::vector<int> match_idxs(min_matches);
		std::vector<easy3d::dvec3> r_pts(min_matches);
		std::vector<easy3d::dvec3> l_pts(min_matches);

		int max_inliers = 0;
		double Mbest[9];

		/* The RANSAC loop: one minimal sample and one model per round. */
		for (int round = 0; round < nRANSAC; round++) {
			/* Take min_matches different random matches. */
			for (int i = 0; i < min_matches; i++) {
				bool found;
				int idx;
				do {
					found = true;
					idx = rand() % num_matches;
					for (int j = 0; j < i; j++) {
						if (match_idxs[j] == idx) {
							found = false;
							break;
						}
					}
				} while (!found);
				match_idxs[i] = idx;
			}

			for (int i = 0; i < min_matches; i++) {
				const int idx1 = matches[match_idxs[i]].key_idx1;
				const int idx2 = matches[match_idxs[i]].key_idx2;

				l_pts[i] = easy3d::dvec3(k1[idx1].x, k1[idx1].y, 1.0);
				r_pts[i] = easy3d::dvec3(k2[idx2].x, k2[idx2].y, 1.0);
			}

			double Mcurr[9];
			// The last argument 0 means: solve the exact model, do not refine.
			align_homography(min_matches, r_pts.data(), l_pts.data(), Mcurr, 0);

			std::vector<int> inliers;
			int num_inliers = count_inliers(k1, k2, matches, Mcurr, RANSACthresh, inliers);

			if (num_inliers > max_inliers) {
				max_inliers = num_inliers;
				memcpy(Mbest, Mcurr, 9 * sizeof(double));
			}
		}

		// Final step: the inliers of the best model, then the refit on all of them.
		std::vector<int> inliers;
		count_inliers(k1, k2, matches, Mbest, RANSACthresh, inliers);
		memcpy(Mout, Mbest, 9 * sizeof(double));
		refine_homography(k1, k2, matches, inliers, Mout);

		return inliers;
	}

}
