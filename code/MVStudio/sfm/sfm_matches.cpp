#include "sfm.h"
#include <easy3d/util/logging.h>

namespace sfm {

	// -----------------------------------------------------------------------------
	// This file works on the table of feature matches: the small wrappers below,
	// the clean-up of the matches (repeats, borders), and the step that rebuilds
	// the table from the 3D points after a bundle adjustment.
	// A match is a pair of key indices, one in each image of the pair. The table
	// keeps one list per image pair, and MatchIndex puts the two image indices in
	// a fixed order so a pair and its reverse give the same key.
	// -----------------------------------------------------------------------------

	/* Remove every match of every image pair. */
	void SfM::remove_all_matches() {
		match_table_.remove_all();
	}

	/* Mark a pair of images as matched. The list itself may stay empty. */
	void SfM::set_match(int img1, int img2) {
		match_table_.set_match(MatchIndex(img1, img2));
	}

	/* Remove the list of a pair of images. */
	void SfM::remove_match(int img1, int img2) {
		match_table_.remove_match(MatchIndex(img1, img2));
	}

	/* Tell whether the table holds a list for the pair. */
	bool SfM::images_match(int img1, int img2) {
		return match_table_.contains(MatchIndex(img1, img2));
	}

	/* Keep at most one match per key of the second image of each pair.
	 *
	 * When a feature of image i matches several features of image j, only the
	 * first match is kept; the others are erased. A pair that keeps fewer than
	 * option_.min_num_feat_matches matches is removed from the table, because it
	 * cannot give a reliable two-frame geometry: the pair is walking on a few
	 * coincidences, not on a real overlap.
	 */
	void SfM::prune_multiple_matches() {
		unsigned int num_images = num_of_images();

		for (unsigned int i = 0; i < num_images; i++) {
			std::vector<unsigned int> remove;

			MatchTable::MatchAdjList::iterator iter;
			for (iter = match_table_.begin(i); iter != match_table_.end(i); iter++) {
				HashSetInt seen;

				int num_pruned = 0;
				std::vector<KeypointMatch> &list = iter->match_list;

				// Walk the list. seen holds the keys of image j that were kept; a key
				// that appears again is a repeat and is erased in place.
				int num_matches = (int)list.size();
				for (int k = 0; k < num_matches; k++) {
					int idx2 = list[k].key_idx2;

					// if (GetKey(j,idx2).m_extra != -1) {
					if (seen.find(idx2) != seen.end()) {
						/* This is a repeat */
						// printf("[%d] Pruning repeat %d\n", i, idx2);
						list.erase(list.begin() + k);
						num_matches--;
						k--;

						num_pruned++;
					}
					else {
						/* Mark this key as matched */
						seen.insert(idx2);
					}
				}

				unsigned int j = iter->index; // first;
				//LOG(INFO) << "Pruned [" << i << ", " << j << "] = " << num_pruned << " / " << num_matches + num_pruned << std::endl;

				// Too few matches left: mark the pair for removal. The list is edited
				// after the loop, so that the iteration stays valid.
				if (num_matches < option_.min_num_feat_matches) {
					remove.push_back(iter->index); // first);
				}
			}

			for (unsigned int j = 0; j < remove.size(); j++) {
				int idx2 = remove[j];
				match_table_.remove_match(MatchIndex(i, idx2));
				LOG(DETAIL) << "Removing [" << i << ", " << idx2 << "]" << std::endl;
			}
		}
	}

	/* Drop the matches whose keys are too close to an image border, for every
	 * pair. The width comes from option_.keypoint_border_width.
	 */
	void SfM::remove_border_matches() {
		int num = num_of_images();
		for (int i = 0; i < num; i++) {
			for (int j = i + 1; j < num; j++) {
 				if (!images_match(i, j))
 					continue;
 
				remove_border_matches(i, j, option_.keypoint_border_width);
 			}
 		}
	}

	/* Drop the matches whose keys are too close to the bottom edge, for every
	 * pair. The width comes from option_.keypoint_border_bottom. This is useful
	 * when the bottom of the images is a moving object, for example a car hood.
	 */
	void SfM::remove_bottom_matches() {
		int num = num_of_images();
		for (int i = 0; i < num; i++) {
			for (int j = i + 1; j < num; j++) {
				if (!images_match(i, j))
					continue;

				remove_bottom_matches(i, j, option_.keypoint_border_bottom);
			}
		}
	}


	/* Remove matches close to the edges of the two given images.
	 *
	 * Key coordinates are centred on the image (0, 0 in the middle) and the y axis
	 * points up, so the valid box is half of the image size on each side, less
	 * the border width. A match is erased when any of its two keys falls outside
	 * this box in its own image.
	 */
	void SfM::remove_border_matches(int i1, int i2, int border_width) {
		MatchIndex idx(i1, i2);

		assert(match_table_.contains(idx));
		assert(image_data_[i1].keys_loaded);
		assert(image_data_[i2].keys_loaded);

		std::vector<KeypointMatch>& list = match_table_.match_list(idx);
		int num_matches = (int)list.size();

		int w1 = image_data_[i1].width();
		int h1 = image_data_[i1].height();
		int w2 = image_data_[i2].width();
		int h2 = image_data_[i2].height();

		// Valid range of the keys in each image. Both images are needed: they can
		// have different sizes.
		double w1_min = -0.5 * w1 + border_width;
		double w1_max = 0.5 * w1 - border_width;
		double h1_min = -0.5 * h1 + border_width;
		double h1_max = 0.5 * h1 - border_width;

		double w2_min = -0.5 * w2 + border_width;
		double w2_max = 0.5 * w2 - border_width;
		double h2_min = -0.5 * h2 + border_width;
		double h2_max = 0.5 * h2 - border_width;

		int num_removed = 0;
		for (int k = 0; k < num_matches; k++) {
			KeypointMatch &m = list[k];

			const Keypoint &k1 = image_data_[i1].keys[m.key_idx1];
			const Keypoint &k2 = image_data_[i2].keys[m.key_idx2];

			if (k1.x < w1_min || k1.x > w1_max ||
				k1.y < h1_min || k1.y > h1_max ||
				k2.x < w2_min || k2.x > w2_max ||
				k2.y < h2_min || k2.y > h2_max) {

				/* Erase this match */
				list.erase(list.begin() + k);
				k--;
				num_matches--;

				num_removed++;
			}
		}

		LOG(DETAIL) << "Removed " << num_removed << " matches from pair (" << i1 << ", " << i2 << ")" << std::endl;
	}

	/* Remove matches close to the bottom edge of the two given images.
	 *
	 * The y axis points up, so the bottom edge is y = -height / 2, which becomes
	 * -height/2 + border_width. Only the y coordinate is tested here.
	 */
	void SfM::remove_bottom_matches(int i1, int i2, int border_width)
	{
		MatchIndex idx(i1, i2);

		// assert(m_match_lists.find(idx) != m_match_lists.end());
		assert(match_table_.contains(idx));
		assert(image_data_[i1].keys_loaded);
		assert(image_data_[i2].keys_loaded);

		std::vector<KeypointMatch> &list = match_table_.match_list(idx);
		// m_match_lists[idx];
		int num_matches = (int)list.size();

		int h1 = image_data_[i1].height();
		int h2 = image_data_[i2].height();

		// Lowest accepted y, in the centred coordinates of each image.
		double h1_min = -0.5 * h1 + border_width;
		double h2_min = -0.5 * h2 + border_width;

		int num_removed = 0;
		for (int k = 0; k < num_matches; k++) {
			KeypointMatch &m = list[k];

			const Keypoint &k1 = image_data_[i1].keys[m.key_idx1];
			const Keypoint &k2 = image_data_[i2].keys[m.key_idx2];

			if (k1.y < h1_min || k2.y < h2_min) {
				/* Erase this match */
				list.erase(list.begin() + k);
				k--;
				num_matches--;
				num_removed++;
			}
		}

		LOG(DETAIL) << "Removed " << num_removed << " matches from pair (" << i1 << ", " << i2 << ")" << std::endl;
	}


	/* Make match lists symmetric.
	 *
	 * The table keeps one list per pair of images, and the pair (i, j) can hold a
	 * list while the pair (j, i) is empty. This step copies each list to the
	 * reverse pair with the two key indices swapped, so a lookup with either
	 * order of the images gives the same matches. Lists of the same pair are
	 * processed once: the loop skips pairs whose second index is not larger than
	 * the first one.
	 */
	void SfM::make_match_lists_symmetric()
	{
		unsigned int num_images = num_of_images();

		std::vector<MatchIndex> matches;
		for (unsigned int i = 0; i < num_images; i++) {
			MatchTable::MatchAdjList::const_iterator iter;
			for (iter = match_table_.begin(i); iter != match_table_.end(i); iter++) {
				unsigned int j = iter->index; // iter->second;

				if (j <= i)
					continue;

				assert(images_match(i, j));

				MatchIndex idx(i, j);
				MatchIndex idx_rev(j, i);

				const std::vector<KeypointMatch> &list = iter->match_list;
				int num_matches = (int)list.size();

				// Create the empty reverse list, then fill it match by match.
				match_table_.set_match(idx_rev);
				match_table_.clear_match(idx_rev);

				for (int k = 0; k < num_matches; k++) {
					KeypointMatch m1, m2;

					m1 = list[k];

					m2.key_idx1 = m1.key_idx2;
					m2.key_idx2 = m1.key_idx1;

					match_table_.add_match(idx_rev, m2);
				}

				matches.push_back(idx);
			}
		}

		int num_matches = (int)matches.size();
		for (int i = 0; i < num_matches; i++) {
			unsigned int img1 = matches[i].first;
			unsigned int img2 = matches[i].second;
			set_match(img2, img1);
		}

		matches.clear();
	}


	/* Use the bundle-adjusted points to create a new set of matches.
	 *
	 * Every 3D point that at least "threshold" cameras see turns into a match
	 * between each pair of those cameras: the two keys of the point in the two
	 * images. The old table is dropped, so the result holds only matches that
	 * survived the reconstruction. This runs after the bundle adjustment, when
	 * the outliers are gone.
	 */
	void SfM::set_matches_from_points(int threshold) {
		/* Clear all matches */
		remove_all_matches();

		int num_points = (int)point_data_.size();
		for (int i = 0; i < num_points; i++) {
			// A point with few views is not reliable, so it adds no match.
			int num_views = (int)point_data_[i].views.size();
			if (num_views < threshold)
				continue;

			// All ordered pairs of views. The reverse pair gets the swapped keys.
			for (int j = 0; j < num_views; j++) {
				for (int k = 0; k < num_views; k++) {
					if (j == k) continue;

					ImageKey view1 = point_data_[i].views[j];
					ImageKey view2 = point_data_[i].views[k];

					int v1 = view1.first;
					int v2 = view2.first;

					int k1 = view1.second;
					int k2 = view2.second;

					KeypointMatch m;
					m.key_idx1 = k1;
					m.key_idx2 = k2;

					set_match(v1, v2);
					MatchIndex idx(v1, v2);
					match_table_.add_match(idx, m);
				}
			}
		}
	}


}