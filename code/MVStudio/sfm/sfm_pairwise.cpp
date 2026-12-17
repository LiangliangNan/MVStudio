#include "sfm.h"
#include "two_view.h"

#include <easy3d/util/logging.h>

#include <algorithm>
#include <cassert>
#include <queue>
#include <unordered_set>


namespace sfm {

	// -----------------------------------------------------------------------------
	// Matches, two-view geometry and tracks.
	//
	// A match is a pair of key indices, one in each image of the pair. The match
	// table keeps one list per image pair. The two-view tests remove matches that
	// break the epipolar geometry, and the tracks merge the remaining matches into
	// features seen by several images.
	// -----------------------------------------------------------------------------

	void SfM::remove_all_matches() {
		match_table_.remove_all();
	}

	void SfM::set_match(int img1, int img2) {
		match_table_.set_match(MatchIndex(img1, img2));
	}

	void SfM::remove_match(int img1, int img2) {
		match_table_.remove_match(MatchIndex(img1, img2));
	}

	bool SfM::images_match(int img1, int img2) {
		return match_table_.contains(MatchIndex(img1, img2));
	}


	/* Keep at most one match per key of the second image of each pair. A pair that
	 * keeps fewer than option_.min_num_feat_matches matches is removed. */
	void SfM::prune_multiple_matches() {
		const unsigned int num_images = num_of_images();

		for (unsigned int i = 0; i < num_images; i++) {
			std::vector<unsigned int> remove;

			for (MatchTable::MatchAdjList::iterator iter = match_table_.begin(i);
				iter != match_table_.end(i); iter++) {
				std::unordered_set<int> seen;
				std::vector<KeypointMatch> &list = iter->match_list;

				int num_matches = (int)list.size();
				for (int k = 0; k < num_matches; k++) {
					const int idx2 = list[k].key_idx2;
					if (seen.find(idx2) != seen.end()) {
						/* This is a repeat */
						list.erase(list.begin() + k);
						num_matches--;
						k--;
					}
					else {
						seen.insert(idx2);
					}
				}

				if (num_matches < option_.min_num_feat_matches)
					remove.push_back(iter->index);
			}

			for (unsigned int j = 0; j < remove.size(); j++) {
				const int idx2 = remove[j];
				match_table_.remove_match(MatchIndex(i, idx2));
				LOG(DETAIL) << "Removing [" << i << ", " << idx2 << "]" << std::endl;
			}
		}
	}


	void SfM::remove_border_matches() {
		const int num = num_of_images();
		for (int i = 0; i < num; i++) {
			for (int j = i + 1; j < num; j++) {
				if (!images_match(i, j))
					continue;
				remove_border_matches(i, j, option_.keypoint_border_width);
			}
		}
	}

	void SfM::remove_bottom_matches() {
		const int num = num_of_images();
		for (int i = 0; i < num; i++) {
			for (int j = i + 1; j < num; j++) {
				if (!images_match(i, j))
					continue;
				remove_bottom_matches(i, j, option_.keypoint_border_bottom);
			}
		}
	}

	/* Remove matches close to the edges of the two given images. Key coordinates
	 * are centred on the image and the y axis points up. */
	void SfM::remove_border_matches(int i1, int i2, int border_width) {
		MatchIndex idx(i1, i2);

		assert(match_table_.contains(idx));
		assert(image_data_[i1].keys_loaded);
		assert(image_data_[i2].keys_loaded);

		std::vector<KeypointMatch>& list = match_table_.match_list(idx);
		int num_matches = (int)list.size();

		const int w1 = image_data_[i1].width();
		const int h1 = image_data_[i1].height();
		const int w2 = image_data_[i2].width();
		const int h2 = image_data_[i2].height();

		const double w1_min = -0.5 * w1 + border_width;
		const double w1_max = 0.5 * w1 - border_width;
		const double h1_min = -0.5 * h1 + border_width;
		const double h1_max = 0.5 * h1 - border_width;

		const double w2_min = -0.5 * w2 + border_width;
		const double w2_max = 0.5 * w2 - border_width;
		const double h2_min = -0.5 * h2 + border_width;
		const double h2_max = 0.5 * h2 - border_width;

		int num_removed = 0;
		for (int k = 0; k < num_matches; k++) {
			const KeypointMatch &m = list[k];
			const Keypoint &k1 = image_data_[i1].keys[m.key_idx1];
			const Keypoint &k2 = image_data_[i2].keys[m.key_idx2];

			if (k1.x < w1_min || k1.x > w1_max ||
				k1.y < h1_min || k1.y > h1_max ||
				k2.x < w2_min || k2.x > w2_max ||
				k2.y < h2_min || k2.y > h2_max) {
				list.erase(list.begin() + k);
				k--;
				num_matches--;
				num_removed++;
			}
		}

		LOG(DETAIL) << "Removed " << num_removed << " matches from pair (" << i1 << ", " << i2 << ")" << std::endl;
	}

	/* Remove matches close to the bottom edge of the two given images. */
	void SfM::remove_bottom_matches(int i1, int i2, int border_width) {
		MatchIndex idx(i1, i2);

		assert(match_table_.contains(idx));
		assert(image_data_[i1].keys_loaded);
		assert(image_data_[i2].keys_loaded);

		std::vector<KeypointMatch> &list = match_table_.match_list(idx);
		int num_matches = (int)list.size();

		const int h1 = image_data_[i1].height();
		const int h2 = image_data_[i2].height();

		const double h1_min = -0.5 * h1 + border_width;
		const double h2_min = -0.5 * h2 + border_width;

		int num_removed = 0;
		for (int k = 0; k < num_matches; k++) {
			const KeypointMatch &m = list[k];
			const Keypoint &k1 = image_data_[i1].keys[m.key_idx1];
			const Keypoint &k2 = image_data_[i2].keys[m.key_idx2];

			if (k1.y < h1_min || k2.y < h2_min) {
				list.erase(list.begin() + k);
				k--;
				num_matches--;
				num_removed++;
			}
		}

		LOG(DETAIL) << "Removed " << num_removed << " matches from pair (" << i1 << ", " << i2 << ")" << std::endl;
	}


	/* Copy each match list to the reverse pair with the two key indices swapped. */
	void SfM::make_match_lists_symmetric() {
		const unsigned int num_images = num_of_images();

		for (unsigned int i = 0; i < num_images; i++) {
			for (MatchTable::MatchAdjList::const_iterator iter = match_table_.begin(i);
				iter != match_table_.end(i); iter++) {
				const unsigned int j = iter->index;
				if (j <= i)
					continue;

				assert(images_match(i, j));

				MatchIndex idx_rev(j, i);
				const std::vector<KeypointMatch> &list = iter->match_list;
				const int num_matches = (int)list.size();

				match_table_.set_match(idx_rev);

				for (int k = 0; k < num_matches; k++) {
					const KeypointMatch &m1 = list[k];
					match_table_.add_match(idx_rev, KeypointMatch(m1.key_idx2, m1.key_idx1));
				}
			}
		}
	}


	/* Rebuild the match table from the 3D points: every pair of views of a point
	 * becomes a match. */
	void SfM::set_matches_from_points() {
		remove_all_matches();

		const int num_points = (int)point_data_.size();
		for (int i = 0; i < num_points; i++) {
			const int num_views = (int)point_data_[i].views.size();

			for (int j = 0; j < num_views; j++) {
				for (int k = 0; k < num_views; k++) {
					if (j == k)
						continue;

					const ImageKey view1 = point_data_[i].views[j];
					const ImageKey view2 = point_data_[i].views[k];

					const int v1 = view1.first;
					const int v2 = view2.first;

					set_match(v1, v2);
					match_table_.add_match(MatchIndex(v1, v2),
						KeypointMatch(view1.second, view2.second));
				}
			}
		}
	}


	/* Run the two-view tests, make the match lists symmetric and build the tracks. */
	void SfM::compute_geometric_constraints() {
		compute_epipolar_geometry(true);
		compute_transforms(false);
		make_match_lists_symmetric();
		compute_tracks();
	}


	/* Compute epipolar geometry between all matching images. */
	void SfM::compute_epipolar_geometry(bool remove_bad_matches) {
		transforms_.clear();

		std::vector<MatchIndex> remove;

		const int num_images = num_of_images();
		for (int i = 0; i < num_images; i++) {
			for (MatchTable::MatchAdjList::iterator iter = match_table_.begin(i);
				iter != match_table_.end(i); iter++) {
				const unsigned int j = iter->index;

				assert(images_match(i, j));

				MatchIndex idx(i, j);
				MatchIndex idx_rev(j, i);

				const bool connect12 = compute_epipolar_geometry(i, j, remove_bad_matches);
				if (!connect12 && remove_bad_matches) {
					remove.push_back(idx);
					remove.push_back(idx_rev);
				}
			}
		}

		const int num_removed = (int)remove.size();
		for (int i = 0; i < num_removed; i++)
			remove_match(remove[i].first, remove[i].second);
	}


	/* Compute epipolar geometry between a given pair of images. Returns true when
	 * the pair keeps at least option_.min_num_feat_matches inliers. */
	bool SfM::compute_epipolar_geometry(int idx1, int idx2, bool remove_bad_matches) {
		if (idx1 == idx2) {
			LOG(WARNING) << "computing epipolar geometry for identical images (ignored)" << std::endl;
			return false;
		}

		assert(image_data_[idx1].keys_loaded);
		assert(image_data_[idx2].keys_loaded);

		MatchIndex offset(idx1, idx2);
		std::vector<KeypointMatch> &list = match_table_.match_list(offset);

		double F[9];
		std::vector<int> inliers = estimate_fundamental_matrix(
			image_data_[idx1].keys,
			image_data_[idx2].keys,
			list,
			option_.fmatrix_rounds,
			option_.fmatrix_threshold,
			F);

		const int num_inliers = (int)inliers.size();
		if (remove_bad_matches) {
			std::vector<KeypointMatch> new_match_list;
			new_match_list.reserve(num_inliers);
			for (int i = 0; i < num_inliers; i++)
				new_match_list.push_back(list[inliers[i]]);

			list.clear();
			list = new_match_list;
		}

		return num_inliers >= option_.min_num_feat_matches;
	}


	/* Compute a homography between all matching images. */
	void SfM::compute_transforms(bool remove_bad_matches) {
		transforms_.clear();

		const int num_images = num_of_images();
		for (int i = 0; i < num_images; i++) {
			for (MatchTable::MatchAdjList::iterator iter = match_table_.begin(i);
				iter != match_table_.end(i); iter++) {
				const unsigned int j = iter->index;

				assert(images_match(i, j));

				MatchIndex idx(i, j);
				MatchIndex idx_rev(j, i);

				const bool connect12 = compute_transform(i, j, remove_bad_matches);
				if (!connect12 && remove_bad_matches) {
					match_table_.remove_match(idx);
					match_table_.remove_match(idx_rev);
				}
			}
		}
	}


	/* Compute the homography between a given pair of images. */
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
		std::vector<int> inliers = estimate_homography(
			image_data_[idx1].keys,
			image_data_[idx2].keys,
			list,
			option_.homography_rounds,
			option_.homography_threshold,
			M);

		const int num_inliers = (int)inliers.size();
		if (remove_bad_matches) {
			std::vector<KeypointMatch> new_match_list;
			new_match_list.reserve(num_inliers);
			for (int i = 0; i < num_inliers; i++)
				new_match_list.push_back(list[inliers[i]]);

			list.clear();
			list = new_match_list;
		}

		const int MIN_INLIERS = 10;
		if (num_inliers >= MIN_INLIERS) {
			transforms_[offset].inlier_ratio = ((double)num_inliers) / ((double)list.size());
			return true;
		}
		return false;
	}


	/* Order two matches by the key index in the first image. */
	static bool compare_first(const KeypointMatch &k1, const KeypointMatch &k2) {
		return (k1.key_idx1 < k2.key_idx1);
	}


	/* Merge the matches of all images into tracks with a breadth first search. */
	void SfM::compute_tracks() {
		const int num_images = num_of_images();

		/* Clear all marks for new images */
		for (int i = 0; i < num_images; i++) {
			if (match_table_.num_of_neighbors(i) == 0)
				continue;

			const int num_features = image_data_[i].num_of_keys();
			image_data_[i].key_flags.resize(num_features);
		}

		// Sort every match list by the key of the first image.
		for (int i = 0; i < num_images; i++) {
			for (MatchTable::MatchAdjList::iterator iter = match_table_.begin(i);
				iter != match_table_.end(i); iter++) {
				std::vector<KeypointMatch> &list = iter->match_list;
				sort(list.begin(), list.end(), compare_first);
			}
		}

		std::vector<char> img_marked(num_images, 0);
		std::vector<int> touched;
		touched.reserve(num_images);

		std::vector<TrackData> tracks;
		for (int i = 0; i < num_images; i++) {
			const int num_features = image_data_[i].num_of_keys();

			if (match_table_.num_of_neighbors(i) == 0)
				continue;

			for (int j = 0; j < num_features; j++) {
				ImageKeyVector features;
				std::queue<ImageKey> features_queue;

				if (image_data_[i].key_flags[j])
					continue; // already visited this feature

				/* Reset flags. touched holds the images marked during the previous
				 * search, so clearing it is cheaper than clearing all images. */
				for (int k = 0; k < (int)touched.size(); k++)
					img_marked[touched[k]] = 0;
				touched.clear();

				/* Do a breadth first search given this feature */
				image_data_[i].key_flags[j] = true;

				features.push_back(ImageKey(i, j));
				features_queue.push(ImageKey(i, j));

				img_marked[i] = 1;
				touched.push_back(i);

				while (!features_queue.empty()) {
					const ImageKey feature = features_queue.front();
					features_queue.pop();

					const int img1 = feature.first;
					const int f1 = feature.second;
					const KeypointMatch dummy(f1, 0);

					MatchTable::MatchAdjList &nbrs = match_table_.neighbors(img1);

					for (MatchTable::MatchAdjList::iterator iter = nbrs.begin();
						iter != nbrs.end(); iter++) {
						const unsigned int k = iter->index;

						if (img_marked[k])
							continue;

						std::vector<KeypointMatch> &list = match_table_.match_list(MatchIndex(img1, k));

						/* Do a binary search for the feature */
						std::pair<std::vector<KeypointMatch>::iterator,
							std::vector<KeypointMatch>::iterator> p =
							equal_range(list.begin(), list.end(), dummy, compare_first);

						if (p.first == p.second)
							continue;  /* not found */

						assert((p.first)->key_idx1 == f1);
						const int idx2 = (p.first)->key_idx2;

						assert(idx2 < image_data_[k].num_of_keys());

						if (image_data_[k].key_flags[idx2])
							continue;

						/* Mark and push the point */
						image_data_[k].key_flags[idx2] = true;
						features.push_back(ImageKey(k, idx2));
						features_queue.push(ImageKey(k, idx2));

						img_marked[k] = 1;
						touched.push_back(k);
					}
				}

				// Two views are the minimum for a track; one view gives no depth.
				if (features.size() >= 2)
					tracks.push_back(TrackData{ features, -1 });
			}
		}

		const int num_tracks = (int)tracks.size();
		LOG(DETAIL) << "found " << num_tracks << " points" << std::endl;

		/* Create the new consistent match lists. Each image keeps two parallel
		 * lists: the track index of every visible point, and the key index of that
		 * point in the image. */
		for (int i = 0; i < num_tracks; i++) {
			const int num_features = (int)tracks[i].views.size();
			for (int j = 0; j < num_features; j++) {
				const int img1 = tracks[i].views[j].first;
				const int key1 = tracks[i].views[j].second;

				image_data_[img1].visible_points.push_back(i);
				image_data_[img1].visible_keys.push_back(key1);
			}
		}

		track_data_ = tracks;

		/* Set match flags: a pair of images is matched when one track sees both. */
		remove_all_matches();

		for (int i = 0; i < num_tracks; i++) {
			const TrackData &track = track_data_[i];
			const int num_views = (int)track.views.size();

			for (int j = 0; j < num_views; j++) {
				const int img1 = track.views[j].first;
				assert(img1 >= 0 && img1 < num_images);

				for (int k = j + 1; k < num_views; k++) {
					const int img2 = track.views[k].first;
					assert(img2 >= 0 && img2 < num_images);

					set_match(img1, img2);
					set_match(img2, img1);
				}
			}
		}
	}


	/* Store the track index in every key of an image. */
	void SfM::set_tracks(int image) {
		ImageData &img_data = image_data_[image];
		assert(img_data.keys_loaded);

		const int num_tracks = (int)img_data.visible_points.size();
		for (int i = 0; i < num_tracks; i++) {
			const int tr = img_data.visible_points[i];
			const int key = img_data.visible_keys[i];

			assert(key < (int)img_data.keys.size());
			img_data.keys[key].track = tr;
		}
	}


	/* Return the intersection of two int vectors. The output keeps the order of v2. */
	static std::vector<int> vector_intersection(const std::vector<int> &v1, const std::vector<int> &v2)
	{
		std::unordered_set<int> seen;
		for (int i = 0; i < (int)v1.size(); i++)
			seen.insert(v1[i]);

		std::vector<int> intersection;
		for (int i = 0; i < (int)v2.size(); i++) {
			if (seen.find(v2[i]) != seen.end())
				intersection.push_back(v2[i]);
		}
		return intersection;
	}


	/* Rebuild the match list of one pair from the tracks. */
	void SfM::set_matches_from_tracks(int img1, int img2) {
		const std::vector<int> &tracks1 = image_data_[img1].visible_points;
		const std::vector<int> &tracks2 = image_data_[img2].visible_points;

		std::vector<int> isect = vector_intersection(tracks1, tracks2);
		const int num_isect = (int)isect.size();
		if (num_isect == 0)
			return;

		MatchIndex idx(img1, img2);
		std::vector<KeypointMatch> &matches = match_table_.match_list(idx);
		matches.clear();
		matches.resize(num_isect);

		for (int i = 0; i < num_isect; i++) {
			const int tr = isect[i];

			const std::vector<int> &pt1 = image_data_[img1].visible_points;
			std::pair<std::vector<int>::const_iterator,
				std::vector<int>::const_iterator> p = equal_range(pt1.begin(), pt1.end(), tr);
			assert(p.first != p.second);
			const int offset1 = int(p.first - pt1.begin());
			const int k1 = image_data_[img1].visible_keys[offset1];

			const std::vector<int> &pt2 = image_data_[img2].visible_points;
			p = equal_range(pt2.begin(), pt2.end(), tr);
			assert(p.first != p.second);
			const int offset2 = int(p.first - pt2.begin());
			const int k2 = image_data_[img2].visible_keys[offset2];

			matches[i] = KeypointMatch(k1, k2);
		}
	}


	/* Count the tracks that both images see. The extra field of a track is used
	 * as a temporary mark: 0 for a track of image 2, then 1 for a track of image 1. */
	int SfM::get_num_track_matches(int img1, int img2) {
		const std::vector<int> &tracks1 = image_data_[img1].visible_points;
		const std::vector<int> &tracks2 = image_data_[img2].visible_points;

		for (std::vector<int>::const_iterator iter = tracks2.begin(); iter != tracks2.end(); iter++)
			track_data_[*iter].extra = 0;

		for (std::vector<int>::const_iterator iter = tracks1.begin(); iter != tracks1.end(); iter++)
			track_data_[*iter].extra = 1;

		int num_isect = 0;
		for (std::vector<int>::const_iterator iter = tracks2.begin(); iter != tracks2.end(); iter++)
			num_isect += track_data_[*iter].extra;

		return num_isect;
	}

}
