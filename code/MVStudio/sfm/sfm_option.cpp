#include "sfm_option.h"


SfmOption::SfmOption() {
	/* Input and output files. MVStudio gives the real paths of the project. */
	key_directory = "./keys";
	match_table_file = "match_table.txt";
	bundle_output_file = "bundle.out";

	/* The full bundle adjustment runs by default. */
	skip_full_bundle = false;

	/* Off by default, so the focal length can follow the images. */
	fixed_focal_length = false;
	/* Same value as the Bundler default: about a 62 degree field of view for a
	 * 640 pixel wide image. Only used by an image without a focal length. */
	init_focal_length = 532.0;

	use_camera_constraints = false;

	/* On by default: each focal length is pulled toward its value from the image
	 * list. Without this pull a single camera may drift by tens of percent. */
	constrain_focal = true;
	/* The value of the Bundler README. It is soft: a real focal length error of a
	 * few percent still wins over the pull. */
	constrain_focal_weight = 0.0001;

	/* On by default, as in the Bundler README. The terms are held near zero by
	 * set_camera_constraints(). */
	estimate_distortion = true;

	/* 0 keeps every key. A border of a few pixels helps with strong lens distortion. */
	keypoint_border_width = 0;
	keypoint_border_bottom = 0;

	/* The Bundler default: 16 matches are enough for a usable two-view geometry. */
	min_num_feat_matches = 16;
	/* 2 degrees. A smaller angle gives a depth that is too uncertain to be useful. */
	ray_angle_threshold = 2.0;

	/* 256 rounds are enough for a 4 point model with mostly good matches. */
	homography_rounds = 256;
	homography_threshold = 6.0;

	/* The fundamental matrix needs more rounds than the homography. */
	fmatrix_rounds = 2048;
	fmatrix_threshold = 9.0;

	/* 4 pixels: a tighter test than the epipolar one, because the pose search
	 * already removed most outliers. */
	projection_estimation_threshold = 4.0;

	/* The outlier threshold of the bundle adjustment is clamped to this range. It
	 * adapts to the error of the model between the two values. */
	min_proj_error_threshold = 8.0;
	max_proj_error_threshold = 16.0;
}
