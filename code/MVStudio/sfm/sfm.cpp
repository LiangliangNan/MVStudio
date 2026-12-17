#include "sfm.h"

#include <easy3d/util/logging.h>

#include <algorithm>
#include <cstdlib>


namespace sfm {

	SfM::SfM(SfmOption opt)
		: option_(opt)
	{
	}

	SfM::~SfM() = default;


	void SfM::apply(easy3d::PointCloud* pset) {
		/* The two options disagree: a fixed focal length leaves no parameter for the
		 * distortion to trade against, so the solver cannot work. */
		if (option_.fixed_focal_length && option_.estimate_distortion) {
			LOG(ERROR) << "'fixed_focal_length' and 'estimate_distortion' are incompatible" << std::endl;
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
		const int num_images = num_of_images();
		LOG(DETAIL) << "done. " << num_images << " images." << std::endl;

		/* Step 2: the camera position constraints, when the option asks for them. */
		if (option_.use_camera_constraints)
			read_camera_constraints(option_.camera_constraint_file);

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

		/* Step 6: the two-view geometry of every pair. */
		compute_geometric_constraints();

		/* Step 7: the incremental reconstruction and the point cloud. */
		run_sfm(pset);
	}


	int SfM::num_of_images() const {
		return (int)image_data_.size();
	}

	Keypoint &SfM::get_key(int img, int key) {
		return image_data_[img].keys[key];
	}

	int SfM::num_of_keys(int img) {
		return (int)image_data_[img].keys.size();
	}

}
