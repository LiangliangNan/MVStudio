#include "sfm.h"
#include <easy3d/util/logging.h>
#include <cstdlib>

namespace sfm {


	/* Copy the options and mark that there is no initial pair yet. */
	SfM::SfM(SfmOption opt)
		: option_(opt)
		, point_constraints_(nullptr)
	{
		initial_pair_[0] = -1;
		initial_pair_[1] = -1;
	}

	/* Free the point constraints, when they were read. The image data, the matches
	 * and the tracks are standard vectors, so they free themselves. */
	SfM::~SfM()
	{
		if (point_constraints_)
			delete point_constraints_;
	}

	/* Run the whole pipeline. See the class comment in sfm.h for the order of the
	 * steps. The method fills 'pset' when it is not NULL, writes the bundle files
	 * and logs its progress. It returns without work on a bad option or a bad
	 * input file. */
	void SfM::apply(easy3d::PointCloud* pset) {
		/* The two options disagree: a fixed focal length leaves no parameter for the
		 * distortion to trade against, so the solver cannot work. */
		if (option_.fixed_focal_length && option_.estimate_distortion) {
			LOG(ERROR) << "\'fixed_focal_length\' and \'estimate_distortion\' are incompatible" << std::endl;
			return;
		}

		// Seed before the track step. It runs before run_sfm() and uses rand().
		srand(1);

		/* Step 1: the image list. It also gives the image size and the focal length
		 * that the bundle adjustment starts from. */
		LOG(DETAIL) << "loading image names..." << std::endl;
		load_image_names();
		if (image_data_.empty()) {
            LOG(ERROR) << "empty image data" << std::endl;
			return;
		}
		int num_images = num_of_images();
		LOG(DETAIL) << "done. " << num_images << " images." << std::endl;

		/* Step 2: the camera position constraints, when the option asks for them. */
		if (option_.use_camera_constraints)
			read_camera_constraints(option_.camera_constraint_file);

// 		if (has_geometric_constraints) {
// 			read_geometric_constraints(filename);
// 			return;
// 		}
// 		else 
 		{
			/* Step 3: the matches. A key can match several keys of another image;
			 * keep the best one only. */
			LOG(DETAIL) << "loading match table..." << std::endl;
			load_match_table();
			prune_multiple_matches();

			/* Step 4: the SIFT keys of every image. The matches point into them. */
			LOG(DETAIL) << "loading keys..." << std::endl;
			load_keys();

			/* Step 5: drop the keys near the image border. Such keys often sit on a
			 * lens artifact and match badly. */
			if (option_.keypoint_border_width > 0)
				remove_border_matches();
			if (option_.keypoint_border_bottom > 0)
				remove_bottom_matches();

			compute_geometric_constraints();		// Compute initial image information

// 			save the geometric constraints into file, so you don't need to compute it anymore.
// 			write_geometric_constraints(filename);
		}

		/* Steps 6 and 7: the two-view geometry is ready, so run the incremental
		 * reconstruction and fill the point cloud. */
		run_sfm(pset);

		//if (m_bundle_version < 0.3)
		//	FixReflectionBug();

	}

	/* Return the number of images */
	int  SfM::num_of_images() const { 
		return (int)image_data_.size(); 
	}

	/* Return the number of matches for image pair (img1, img2) */
	/* The match table stores a pair once, with the smaller image index first. */
	int  SfM::num_of_matches(int img1, int img2) const {
		int img_min = std::min(img1, img2);
		int img_max = std::max(img1, img2);

		MatchIndex idx(img_min, img_max);
		return match_table_.num_of_matches(idx);
	}

	/* Return the key with index 'key' of image 'img'. No range check is done:
	 * callers test the index with num_of_keys() first. */
	Keypoint &SfM::get_key(int img, int key) {
		return image_data_[img].keys[key];
	}


	/* Return the number of keys of image 'img'. */
	int SfM::num_of_keys(int img) {
		return (int)image_data_[img].keys.size();
	}



}
