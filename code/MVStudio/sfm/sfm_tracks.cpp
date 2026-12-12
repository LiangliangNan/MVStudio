#include <cstring>
#include "sfm.h"
#include <easy3d/util/logging.h>
#include <queue>
#include <cassert>


namespace sfm {

	// -----------------------------------------------------------------------------
	// This file builds the tracks. A track is one 3D point seen by several
	// images: a list of (image, key) pairs that belong to the same feature.
	// Tracks start as connected groups of matches, and a breadth first search
	// over the match table finds them. The tracks then replace the raw matches:
	// a match is accepted only when a track explains it.
	// -----------------------------------------------------------------------------

	/* Order two matches by the key index in the first image.
	 *
	 * The match lists are sorted with this rule, so that equal_range can search
	 * for the matches of one key with a binary search.
	 */
	static bool CompareFirst(const KeypointMatch &k1, const KeypointMatch &k2) {
		return (k1.key_idx1 < k2.key_idx1);
	}


	/* Compute a set of tracks that explain the matches.
	 *
	 * The method walks the match graph: it starts at a key that was not visited
	 * yet, looks for its matches in the neighbour images, and continues with the
	 * matched keys (breadth first search). The visited group is one track. A
	 * track needs at least two views, because one view alone gives no 3D point.
	 *
	 * new_image_start is the first image that was not registered before the last
	 * bundle adjustment. A new image may only connect to other new images, so the
	 * old tracks keep their shape and the new images join them through the old
	 * ones. Pass 0 to allow every connection.
	 *
	 * The method ends by rebuilding the match table: a pair of images is matched
	 * only when a track sees both, and repeats and inconsistent links disappear.
	 */
	void SfM::compute_tracks(int new_image_start)
	{
		int num_images = num_of_images();

		/* Clear all marks for new images */
		for (int i = 0; i < num_images; i++) {
			/* If this image has no neighbors, don't worry about its keys */
			int num_nbrs = (int)match_table_.num_of_neighbors(i);
			if (num_nbrs == 0)
				continue;

			int num_features = image_data_[i].num_of_keys();
			image_data_[i].key_flags.resize(num_features);
		}

		// Sort every match list by the key of the first image. The search below
		// uses equal_range, which needs the sorted order.
		for (int i = 0; i < num_images; i++) {
			MatchTable::MatchAdjList::iterator iter;
			for (iter = match_table_.begin(i); iter != match_table_.end(i); iter++) {
				// MatchIndex idx = *iter;
				std::vector<KeypointMatch> &list = iter->match_list; // iter->second; // m_match_lists[idx];
				sort(list.begin(), list.end(), CompareFirst);
			}
		}

		bool *img_marked = new bool[num_images]();
		memset(img_marked, 0, num_images * sizeof(bool));

		std::vector<int> touched;
		touched.reserve(num_images);

		int pt_idx = 0;
		std::vector<TrackData> tracks;
		for (int i = 0; i < num_images; i++) {
			int num_features = image_data_[i].num_of_keys();

			/* If this image has no neighbors, skip it */
			int num_nbrs = (int)match_table_.num_of_neighbors(i);
			if (num_nbrs == 0)
				continue;

			for (int j = 0; j < num_features; j++) {
				ImageKeyVector features;
				std::queue<ImageKey> features_queue;

				/* Check if this feature was visited */
				if (image_data_[i].key_flags[j])
					continue; // already visited this feature

				/* Reset flags. touched holds the images marked during the previous
				 * search, so clearing it is cheaper than clearing all images. */
				int num_touched = (int)touched.size();
				for (int k = 0; k < num_touched; k++)
					img_marked[touched[k]] = false;
				touched.clear();

				/* Do a breadth first search given this feature */
				image_data_[i].key_flags[j] = true;

				features.push_back(ImageKey(i, j));
				features_queue.push(ImageKey(i, j));

				img_marked[i] = true;
				touched.push_back(i);

				int num_rounds = 0;
				while (!features_queue.empty()) {
					num_rounds++;

					ImageKey feature = features_queue.front();
					features_queue.pop();

					int img1 = feature.first;
					int f1 = feature.second;
					KeypointMatch dummy;
					dummy.key_idx1 = f1;

					// start_idx records the first allowed neighbour image; the loop
					// below keeps the original rule and visits every neighbour of the
					// current image.
					int start_idx;
					/* Limit new images to point only to other new images */
					if (img1 >= new_image_start) {
						start_idx = new_image_start;
					}
					else {
						start_idx = 0;
					}

					MatchTable::MatchAdjList &nbrs = match_table_.neighbors(img1);

					MatchTable::MatchAdjList::iterator iter;
					for (iter = nbrs.begin(); iter != nbrs.end(); iter++) {
						unsigned int k = iter->index; 

						if (img_marked[k])
							continue;

						MatchIndex base(img1, k);
						std::vector<KeypointMatch> &list = match_table_.match_list(base);

						/* Do a binary search for the feature */
						std::pair<std::vector<KeypointMatch>::iterator,
							std::vector<KeypointMatch>::iterator> p;

						p = equal_range(list.begin(), list.end(),
							dummy, CompareFirst);

						if (p.first == p.second)
							continue;  /* not found */

						assert((p.first)->key_idx1 == f1);
						int idx2 = (p.first)->key_idx2;

						/* Check if we visited this point already. key_flags holds one
						 * entry per key of the image, and stays set once a track used
						 * the key, so a key joins one track only. */
						assert(idx2 < image_data_[k].num_of_keys());

						if (image_data_[k].key_flags[idx2])
							continue;

						/* Mark and push the point */
						image_data_[k].key_flags[idx2] = true;
						features.push_back(ImageKey(k, idx2));
						features_queue.push(ImageKey(k, idx2));

						img_marked[k] = true;
						touched.push_back(k);
					}
				} /* while loop */

				// Two views are the minimum for a track; one view gives no depth.
				if (features.size() >= 2) {
					//LOG(INFO) << "point with " << features.size() << " projections found" << std::endl;
					tracks.push_back(TrackData(features));
					pt_idx++;
				}
				else {
					// printf("Feature only has %d points (%d inconsistent)\n", 
					//       (int) features.size(), num_inconsistent);
				}

			} /* for loop over features */
		} /* for loop over images */

		LOG(DETAIL) << "found " << pt_idx << " points" << std::endl;

		if (pt_idx != (int)tracks.size()) {
			LOG(ERROR) << "point count inconsistent" << std::endl;
		}

		/* Clear match lists */
		LOG(DETAIL) << "clearing match lists..." << std::endl;


		/* Create the new consistent match lists.
		 * Each image keeps two parallel lists: the track index of every visible
		 * point, and the key index of that point in the image. The two lists have
		 * the same length, and the same position describes the same view. */
		LOG(DETAIL) << "creating consistent match lists..." << std::endl;

		int num_pts = pt_idx;
		for (int i = 0; i < num_pts; i++) {
			int num_features = (int)tracks[i].views.size();

			for (int j = 0; j < num_features; j++) {
				int img1 = tracks[i].views[j].first;
				int key1 = tracks[i].views[j].second;

				image_data_[img1].visible_points.push_back(i);
				image_data_[img1].visible_keys.push_back(key1);
			}
		}

		/* Save the tracks */
		track_data_ = tracks;

		LOG(DETAIL) << "done" << std::endl;

		//////////////////////////////////////////////////////////////////////////

		/* Set match flags.
		 * A pair of images is matched when one track sees both images. The two
		 * directions are both set, because later steps look up either order. */
		remove_all_matches();

		int num_tracks = (int)track_data_.size();
		for (int i = 0; i < num_tracks; i++) {
			TrackData &track = track_data_[i];
			int num_views = (int)track.views.size();

			for (int j = 0; j < num_views; j++) {
				int img1 = track.views[j].first;
				assert(img1 >= 0 && img1 < num_images);

				for (int k = j + 1; k < num_views; k++) {
					int img2 = track.views[k].first;

					assert(img2 >= 0 && img2 < num_images);

					set_match(img1, img2);
					set_match(img2, img1);
				}
			}
		}
	}


	/* Store the track index in every key of an image.
	 * The keys were loaded before, and the visible lists were filled by
	 * compute_tracks. A key without a track keeps its old value.
	 */
	void SfM::set_tracks(int image) {
		LOG(DETAIL) << "setting tracks for image " << image << std::endl;

		ImageData &img_data = image_data_[image];
		assert(img_data.keys_loaded);

		int num_tracks = (int)img_data.visible_points.size();

		for (int i = 0; i < num_tracks; i++) {
			int tr = img_data.visible_points[i];
			int key = img_data.visible_keys[i];

			assert(key < (int)img_data.keys.size());

			img_data.keys[key].track = tr;
		}
	}




	/* Return the intersection of two int vectors.
	 * A hash set holds the values of the first vector, then the values of the
	 * second vector are tested against it. The output keeps the order of v2.
	 */
	static std::vector<int> vector_intersection(const std::vector<int> &v1, const std::vector<int> &v2)
	{
		std::unordered_set<int> seen;

		int v1_size = (int)v1.size();
		int v2_size = (int)v2.size();

		std::vector<int> intersection;

		for (int i = 0; i < v1_size; i++)
			seen.insert(v1[i]);

		for (int i = 0; i < v2_size; i++) {
			if (seen.find(v2[i]) != seen.end())
				intersection.push_back(v2[i]);
		}

		seen.clear();

		return intersection;
	}


	/* Rebuild the match list of one pair from the tracks.
	 * A track that both images see gives one match: the two keys of the track.
	 * The method assumes that the visible lists are sorted by track index, which
	 * is how compute_tracks fills them; equal_range then finds the key of a
	 * track by a binary search.
	 */
	void SfM::set_matches_from_tracks(int img1, int img2) {
		std::vector<int> &tracks1 = image_data_[img1].visible_points;
		std::vector<int> &tracks2 = image_data_[img2].visible_points;

		std::vector<int> isect = vector_intersection(tracks1, tracks2);

		int num_isect = (int)isect.size();

		if (num_isect == 0)
			return;

		MatchIndex idx(img1, img2);

		std::vector<KeypointMatch> &matches = match_table_.match_list(idx);
		// m_match_lists[idx];

		matches.clear();
		matches.resize(num_isect);

		for (int i = 0; i < num_isect; i++) {
			int tr = isect[i];

			std::pair < std::vector<int>::const_iterator,
				std::vector<int>::const_iterator > p;
			const std::vector<int> &pt1 = image_data_[img1].visible_points;
			p = equal_range(pt1.begin(), pt1.end(), tr);
			assert(p.first != p.second);
			int offset = int(p.first - pt1.begin());
			int k1 = image_data_[img1].visible_keys[offset];

			const std::vector<int> &pt2 = image_data_[img2].visible_points;
			p = equal_range(pt2.begin(), pt2.end(), tr);
			assert(p.first != p.second);
			offset = int(p.first - pt2.begin());
			int k2 = image_data_[img2].visible_keys[offset];

			matches[i] = KeypointMatch(k1, k2);
		}
	}


	/* Count the tracks that both images see.
	 * The extra field of a track is used as a temporary mark: 0 for a track of
	 * image 2, then 1 for a track of image 1. The marks of image 1 are added up,
	 * so the sum is the number of shared tracks. The marks of image 2 are left
	 * at 0, which makes this cheap to call many times.
	 */
	int SfM::get_num_track_matches(int img1, int img2)
	{
		const std::vector<int> &tracks1 = image_data_[img1].visible_points;
		const std::vector<int> &tracks2 = image_data_[img2].visible_points;

		// std::vector<int> isect = GetVectorIntersection(tracks1, tracks2);
		// int num_isect = (int) isect.size();

		std::vector<int>::const_iterator iter;
		for (iter = tracks2.begin(); iter != tracks2.end(); iter++) {
			int track_idx = *iter;
			track_data_[track_idx].extra = 0;
		}

		for (iter = tracks1.begin(); iter != tracks1.end(); iter++) {
			int track_idx = *iter;
			track_data_[track_idx].extra = 1;
		}

		int num_isect = 0;
		for (iter = tracks2.begin(); iter != tracks2.end(); iter++) {
			int track_idx = *iter;
			num_isect += track_data_[track_idx].extra;
		}

		return num_isect;
	}



}