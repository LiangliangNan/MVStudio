
#include <cstring>
#include "register.h"
#include <easy3d/core/types.h>
#include "../../3rd_party/mvglib/matrix_driver.h"
#include "../../3rd_party/mvglib/homography.h"
#include "../../3rd_party/mvglib/horn.h"




/*
 * Two-image motion estimation (RANSAC).
 *
 * This file answers one question: do two images see the same scene, and how does
 * one image map to the other? It tries random minimal samples, solves the model on
 * each sample, counts the matches that agree, and refits the best model on all its
 * inliers.
 *
 * The heavy geometry lives in 3rd_party/mvglib: align_horn() for the similarity and
 * align_homography() for the homography.
 */
namespace sfm {


	/* Counts the matches that agree with M. See the definition below. */
	static int CountInliers(const std::vector<Keypoint> &k1,
		const std::vector<Keypoint> &k2,
		std::vector<KeypointMatch> matches,
		double *M, double thresh, std::vector<int> &inliers);

	static int LeastSquaresFit(const std::vector<Keypoint> &k1,
		const std::vector<Keypoint> &k2,
		std::vector<KeypointMatch> matches, MotionModel mm,
		const std::vector<int> &inliers, double *M);

	/*
	 * Estimate a transform between two sets of keypoints.
	 *
	 * Step 1: choose the size of a minimal sample (3 points for a similarity, 4 for
	 * a homography) and check the number of matches.
	 * Step 2: for every RANSAC trial, take that many different random matches,
	 * lift them to homogeneous 2D points (z = 1), and solve the model:
	 *   - MotionRigid: align_horn(), the closed-form similarity (Horn's method);
	 *   - MotionHomography: align_homography() on exactly 4 points, the DLT solution.
	 * Step 3: count the inliers of the trial model; keep the model with the most.
	 * Step 4: count the inliers again for the best model, then refit it on those
	 * inliers with LeastSquaresFit() and return them.
	 *
	 * The random numbers come from rand(), so the caller must seed it for a
	 * reproducible result. The buffers are freed before the return.
	 *
	 * Returns the inlier indices (into matches); empty when there are too few matches.
	 */
	/* Estimate a transform between two sets of keypoints */
	std::vector<int> estimate_transform(
		const std::vector<Keypoint> &k1,
		const std::vector<Keypoint> &k2,
		const std::vector<KeypointMatch> &matches,
		MotionModel mm,
		int nRANSAC, double RANSACthresh,
		double *Mout)
	{
		// The minimum number of points that defines the model: a similarity needs 3
		// (2 points give 4 equations for 4 unknowns, a third point removes the
		// reflection), a homography needs 4 (8 equations for 8 unknowns).
		int min_matches = -1;
		switch (mm) {
		case MotionRigid:
			min_matches = 3;
			break;
		case MotionHomography:
			min_matches = 4;
			break;
		}

		int *match_idxs = new int[min_matches]();

		int num_matches = (int)matches.size();
		int max_inliers = 0;
		double Mbest[9];

		if (num_matches < min_matches) {
			std::vector<int> empty;
			printf("Cannot estimate rigid transform\n");
			return empty;
		}

		easy3d::dvec3* r_pts = new easy3d::dvec3[min_matches]();
		easy3d::dvec3* l_pts = new easy3d::dvec3[min_matches]();
		double *weight = new double[min_matches]();

		/* The RANSAC loop: one minimal sample and one model per round. */
		for (int round = 0; round < nRANSAC; round++) {
			/* Take min_matches different random matches. The inner do-while draws
			 * again when the index is already in the sample. */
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

			/* Solve for the motion. The points are lifted to (x, y, 1) because both
			 * solvers work in homogeneous coordinates. */

			for (int i = 0; i < min_matches; i++) {
				int idx1 = matches[match_idxs[i]].key_idx1;
				int idx2 = matches[match_idxs[i]].key_idx2;

				l_pts[i].x = k1[idx1].x;
				l_pts[i].y = k1[idx1].y;
				l_pts[i].z = 1.0;

				r_pts[i].x = k2[idx2].x;
				r_pts[i].y = k2[idx2].y;
				r_pts[i].z = 1.0;

				weight[i] = 1.0;
			}

			// Mcurr is the model of this trial, 3 x 3 row-major.
			double Mcurr[9];

			switch (mm)	{
			case MotionRigid:	{
				// Horn's method: R is the rotation, T the shift, Tout the 3 x 3 matrix
				// that combines both, and scale the scale factor. Weight is 1 per point.
				double R[9], T[9], Tout[9], scale;
				align_horn(min_matches, r_pts, l_pts, R, T, Tout, &scale, weight);
				memcpy(Mcurr, Tout, 9 * sizeof(double));
				break;
			}

			case MotionHomography: {
				// The last argument 0 means: solve the exact model, do not refine.
				align_homography(min_matches, r_pts, l_pts, Mcurr, 0);
				break;
			}
			}


			// Count the inliers of this trial and keep the model when it is the best
			// so far. The comparison is strict, so the first best model wins a tie.
			std::vector<int> inliers;
			int num_inliers = CountInliers(k1, k2, matches, Mcurr,
				RANSACthresh, inliers);

			if (num_inliers > max_inliers) {
				max_inliers = num_inliers;
				memcpy(Mbest, Mcurr, 9 * sizeof(double));
			}
		}

		// Final step: the inliers of the best model, then the refit on all of them.
		std::vector<int> inliers;
		CountInliers(k1, k2, matches, Mbest, RANSACthresh, inliers);
		memcpy(Mout, Mbest, 9 * sizeof(double));
		LeastSquaresFit(k1, k2, matches, mm, inliers, Mout);

		// memcpy(Mout, Mbest, 9 * sizeof(double));

		delete[] match_idxs;
		delete[] r_pts;
		delete[] l_pts;
		delete[] weight;

		return inliers;
	}

	/*
	 * Counts the matches that agree with the model M.
	 *
	 * For every match, the point of image 1 goes through M and is divided by the
	 * third coordinate (a perspective divide). The distance to the matched point of
	 * image 2 must be at most thresh pixels.
	 *
	 * inliers is cleared first and receives the indices into matches. Returns the
	 * number of inliers. The matches vector is passed by value; this is a copy of the
	 * small array of pairs for each call.
	 */
	static int CountInliers(const std::vector<Keypoint> &k1,
		const std::vector<Keypoint> &k2,
		std::vector<KeypointMatch> matches,
		double *M, double thresh, std::vector<int> &inliers)
	{
		inliers.clear();
		int count = 0;

		for (unsigned int i = 0; i < matches.size(); i++) {
			/* Determine if the ith feature in f1, when transformed by M,
			 * is within RANSACthresh of its match in f2 (if one exists)
			 *
			 * if so, increment count and append i to inliers */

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

	/*
	 * Refits the model M on a given set of inliers.
	 *
	 * The first loop computes the residual of the model that comes in (sum of the
	 * squared distances in pixels), and the result is only used for a debug print.
	 * The second loop builds the point arrays and the unit weights. The model is
	 * solved with all inliers:
	 *   - MotionRigid: align_horn();
	 *   - MotionHomography: align_homography() with the refine flag = 1.
	 * The last loop computes the residual again after the fit.
	 *
	 * Returns 0. The fitted model is written to M (3 x 3, row-major).
	 */
	/*
	 * Refits the model M on a given set of inliers.
	 *
	 * The first loop computes the residual of the model that comes in (sum of the
	 * squared distances in pixels), and the result is only used for a debug print.
	 * The second loop builds the point arrays and the unit weights. The model is
	 * solved with all inliers:
	 *   - MotionRigid: align_horn();
	 *   - MotionHomography: align_homography() with the refine flag = 1.
	 * The last loop computes the residual again after the fit.
	 *
	 * Returns 0. The fitted model is written to M (3 x 3, row-major).
	 */
	static int LeastSquaresFit(const std::vector<Keypoint> &k1,
		const std::vector<Keypoint> &k2,
		std::vector<KeypointMatch> matches, MotionModel mm,
		const std::vector<int> &inliers, double *M)
	{
		easy3d::dvec3* r_pts = new easy3d::dvec3[inliers.size()]();
		easy3d::dvec3* l_pts = new easy3d::dvec3[inliers.size()]();
		double *weight = new double[inliers.size()]();

		/* Compute residual of the model that comes in. The value is not used later. */
		double error = 0.0;
		for (int i = 0; i < (int)inliers.size(); i++) {
			int idx1 = matches[inliers[i]].key_idx1;
			int idx2 = matches[inliers[i]].key_idx2;

			double r[3], l[3];
			l[0] = k1[idx1].x;
			l[1] = k1[idx1].y;
			l[2] = 1.0;

			r[0] = k2[idx2].x;
			r[1] = k2[idx2].y;
			r[2] = 1.0;

			double rp[3];
			matrix_product(3, 3, 3, 1, M, l, rp);

			rp[0] /= rp[2];
			rp[1] /= rp[2];

			double dx = rp[0] - r[0];
			double dy = rp[1] - r[1];

			error += dx * dx + dy * dy;
		}

		//printf("[LeastSquaresFit] Residual error (before) is %0.3e\n", error);


		for (int i = 0; i < (int)inliers.size(); i++) {
			int idx1 = matches[inliers[i]].key_idx1;
			int idx2 = matches[inliers[i]].key_idx2;

			l_pts[i].x = k1[idx1].x;
			l_pts[i].y = k1[idx1].y;
			l_pts[i].z = 1.0;

			r_pts[i].x = k2[idx2].x;
			r_pts[i].y = k2[idx2].y;
			r_pts[i].z = 1.0;

			weight[i] = 1.0;
		}

		switch (mm) {
		case MotionRigid: {
			double R[9], T[9], Tout[9], scale;
			align_horn((int)inliers.size(), r_pts, l_pts, R, T, Tout, &scale, weight);
			memcpy(M, Tout, 9 * sizeof(double));
			break;
		}

		case MotionHomography: {
			// The last argument 1 means: refine the model with a least-squares step.
			align_homography((int)inliers.size(), r_pts, l_pts, M, 1);
			break;
		}
		}

		/* Compute residual. The result is not used after this loop. */
		error = 0.0;
		for (int i = 0; i < (int)inliers.size(); i++) {
			int idx1 = matches[inliers[i]].key_idx1;
			int idx2 = matches[inliers[i]].key_idx2;

			double r[3], l[3];
			l[0] = k1[idx1].x;
			l[1] = k1[idx1].y;
			l[2] = 1.0;

			r[0] = k2[idx2].x;
			r[1] = k2[idx2].y;
			r[2] = 1.0;

			double rp[3];
			matrix_product(3, 3, 3, 1, M, l, rp);

			rp[0] /= rp[2];
			rp[1] /= rp[2];

			double dx = rp[0] - r[0];
			double dy = rp[1] - r[1];

			error += dx * dx + dy * dy;
		}

		//printf("[LeastSquaresFit] Residual error (after) is %0.3e\n", error);

		delete[] r_pts;
		delete[] l_pts;
		delete[] weight;

		return 0;
	}


}
