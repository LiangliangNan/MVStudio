#include <cstring>
#include "sfm.h"
#include "epipolar.h"
#include "register.h"

#include <easy3d/util/logging.h>
#include "../../3rd_party/mvglib/matrix_driver.h"

#include <cassert>


namespace sfm {

	// -----------------------------------------------------------------------------
	// This file holds the geometric tests between two images:
	//   - the epipolar geometry, given by the fundamental matrix F;
	//   - the planar transform, given by the homography H.
	// The tests run on the matches of a pair, count the inliers, and remove the
	// matches that do not follow the model. The results are stored in transforms_,
	// one record per ordered pair of images.
	// The file also runs the two-frame pose estimation through register.h.
	// -----------------------------------------------------------------------------

	/* Run all the geometric tests, in this order.
	 *
	 * 1. The epipolar test removes the matches that break the two-view geometry.
	 * 2. The homography test keeps a transform for every remaining pair; a pair
	 *    that fits a plane is a poor start for a reconstruction, but the score is
	 *    still useful when the first pair is chosen.
	 * 3. The lists are made symmetric, then the tracks are rebuilt.
	 * new_image_start is passed to the track builder, see compute_tracks().
	 */
	void SfM::compute_geometric_constraints(int new_image_start) {

		compute_epipolar_geometry(true, new_image_start);
		compute_transforms(false, new_image_start);

		make_match_lists_symmetric();

		compute_tracks(new_image_start);
	}


	/* Compute epipolar geometry between all matching images.
	 *
	 * For each pair, the pair version below estimates F. A pair that gives too
	 * few inliers is dropped from the match table, in both orders. When a pair
	 * passes, the fundamental matrix of the reverse pair is the transpose of F,
	 * because swapping the images swaps the two sides of the equation
	 *     x2^T * F * x1 = 0.
	 */
	void SfM::compute_epipolar_geometry(bool remove_bad_matches, int new_image_start) {
		transforms_.clear();

		std::vector<MatchIndex> remove;

		int num_images = num_of_images();
		for (int i = 0; i < num_images; i++) {
			MatchTable::MatchAdjList::iterator iter;
			for (iter = match_table_.begin(i); iter != match_table_.end(i); iter++) {
				unsigned int j = iter->index; // first;

				assert(images_match(i, j));

				MatchIndex idx(i, j);
				MatchIndex idx_rev(j, i);

				// The test also removes the matches that are not inliers, when
				// remove_bad_matches is true.
				bool connect12 = compute_epipolar_geometry(i, j, remove_bad_matches);
				if (!connect12) {
					if (remove_bad_matches) {
						remove.push_back(idx);
						remove.push_back(idx_rev);

						transforms_.erase(idx);
						transforms_.erase(idx_rev);
					}
				}
				else {
					matrix_transpose(3, 3,
						transforms_[idx].fmatrix,
						transforms_[idx_rev].fmatrix);
				}
			}
		}

		int num_removed = (int)remove.size();
		for (int i = 0; i < num_removed; i++) {
			int img1 = remove[i].first;
			int img2 = remove[i].second;
			remove_match(img1, img2);
		}
	}


	/* Compute epipolar geometry between a given pair of images.
	 *
	 * The robust estimator (RANSAC) fits the fundamental matrix F to the matches.
	 * Rounds and threshold come from the options: option_.fmatrix_rounds and
	 * option_.fmatrix_threshold (the threshold is in pixels). The inliers replace
	 * the match list when remove_bad_matches is true.
	 * The pair counts as connected when it keeps at least
	 * option_.min_num_feat_matches inliers.
	 * Returns true when the pair is connected.
	 */
	bool SfM::compute_epipolar_geometry(int idx1, int idx2, bool remove_bad_matches) {
		if (idx1 == idx2) {
			LOG(WARNING) << "computing epipolar geometry for identical images (ignored)" << std::endl;
			return false;
		}

		assert(image_data_[idx1].keys_loaded);
		assert(image_data_[idx2].keys_loaded);

		MatchIndex offset(idx1, idx2);
		MatchIndex offset_rev(idx2, idx1);
		std::vector<KeypointMatch> &list = match_table_.match_list(offset);

		double F[9];
		std::vector<int> inliers = estimate_f_Matrix(
			image_data_[idx1].keys,	
			image_data_[idx2].keys,
			list,
			option_.fmatrix_rounds,
			option_.fmatrix_threshold,
			F
			);

		int num_inliers = (int)inliers.size();
#ifdef _DEBUG
		LOG(DETAIL) << "inliers [" << idx1 << ", " << idx2 << "] = " << num_inliers << " out of " << list.size() << std::endl;
#endif // _DEBUG
		if (remove_bad_matches) {
			/* Refine the matches */
			std::vector<KeypointMatch> new_match_list;

			for (int i = 0; i < num_inliers; i++) {
				new_match_list.push_back(list[inliers[i]]);
			}

			list.clear();
			list = new_match_list;
		}

		// The pair is connected: store F for both orders. The caller fills the
		// transposed matrix of the reverse pair.
		if (num_inliers >= option_.min_num_feat_matches) {
			transforms_[offset] = Transform();
			transforms_[offset_rev] = Transform();

			memcpy(transforms_[offset].fmatrix, F, 9 * sizeof(double));
#ifdef _DEBUG
			LOG(DETAIL) << "inliers [" << idx1 << ", " << idx2 << "] = " << num_inliers << " out of " << list.size() << std::endl;
#endif // _DEBUG
			return true;
		}
		else {
			return false;
		}
	}


	/* Compute a homography between all matching images.
	 *
	 * The homography H maps a key of the first image to a key of the second one
	 * through a plane. The pair version below computes it and the inlier ratio.
	 * A pair that fails is removed from the table, in both orders. When a pair
	 * passes, the reverse transform is the inverse of H.
	 * With _DEBUG defined, the inlier ratios are written to pairwise_scores2.txt.
	 */
	void SfM::compute_transforms(bool remove_bad_matches, int new_image_start) {
		transforms_.clear();

		int num_images = num_of_images();
		for (int i = 0; i < num_images; i++) {
			MatchTable::MatchAdjList::iterator iter;
			for (iter = match_table_.begin(i); iter != match_table_.end(i); iter++) {
				unsigned int j = iter->index;

				assert(images_match(i, j));

				MatchIndex idx(i, j);
				MatchIndex idx_rev(j, i);

				transforms_[idx] = Transform();
				transforms_[idx_rev] = Transform();

				// Remove the pair in both orders when the homography cannot be
				// estimated.
				bool connect12 = compute_transform(i, j, remove_bad_matches);

				if (!connect12) {
					if (remove_bad_matches) {
						match_table_.remove_match(idx);
						match_table_.remove_match(idx_rev);

						transforms_.erase(idx);
						transforms_.erase(idx_rev);
					}
				}
				else {
					// The reverse homography maps the other way, so it is the
					// inverse matrix.
					matrix_invert(3, transforms_[idx].H, transforms_[idx_rev].H);
				}
			}
		}

#ifdef _DEBUG
		/* Print the inlier ratios */
		FILE *f = fopen("pairwise_scores2.txt", "w");

		for (int i = 0; i < num_images; i++) {
			MatchTable::MatchAdjList::iterator iter;

			for (iter = match_table_.begin(i); iter != match_table_.end(i); iter++) {
				unsigned int j = iter->index; // first;
				assert(images_match(i, j));

				MatchIndex idx(i, j);
				fprintf(f, "%d %d %0.5f\n", i, j, transforms_[idx].inlier_ratio);
			}
		}
		fclose(f);
#endif // _DEBUG
	}


	/* Compute the homography between a given pair of images.
	 *
	 * estimate_transform runs RANSAC with the motion model MotionHomography.
	 * Rounds and threshold come from option_.homography_rounds and
	 * option_.homography_threshold (in pixels). The inliers replace the match
	 * list when remove_bad_matches is true.
	 * The pair counts as connected with at least MIN_INLIERS inliers.
	 * The inlier ratio is stored for the step that picks the first image pair.
	 * Returns true when the pair is connected.
	 */
	bool SfM::compute_transform(int idx1, int idx2, bool remove_bad_matches) {
		if (idx1 == idx2) {
			LOG(WARNING) << "computing transform for identical images (ignored)" << std::endl;
			return false;
		}

		assert(image_data_[idx1].keys_loaded);
		assert(image_data_[idx2].keys_loaded);

		MatchIndex offset(idx1, idx2);
		std::vector<KeypointMatch> &list = match_table_.match_list(offset);

		double M[9];
		std::vector<int> inliers = estimate_transform(
			image_data_[idx1].keys,
			image_data_[idx2].keys,
			list, MotionHomography,
			option_.homography_rounds,
			option_.homography_threshold,
			M
			);

		int num_inliers = (int)inliers.size();
#ifdef _DEBUG
		LOG(DETAIL) << "inliers [" << idx1 << ", " << idx2 << "] = " << num_inliers << " out of " << list.size() << std::endl;
#endif // _DEBUG
		if (remove_bad_matches) {
			/* Refine the matches */
			std::vector<KeypointMatch> new_match_list;

			for (int i = 0; i < num_inliers; i++) {
				new_match_list.push_back(list[inliers[i]]);
			}

			list.clear();
			list = new_match_list;
		}

		// A homography needs fewer inliers than the epipolar test, because it is
		// only a check of planarity and a score of the pair.
#define MIN_INLIERS 10
		if (num_inliers >= MIN_INLIERS) {
			transforms_[offset].num_inliers = num_inliers;
			transforms_[offset].inlier_ratio = ((double)num_inliers) / ((double)list.size());

			memcpy(transforms_[offset].H, M, 9 * sizeof(double));
			return true;
		}
		else {
			return false;
		}
	}



}