#include "sfm_option.h"


/* Set the default of every field. The comments give the reason of each value.
 * MVStudio replaces the paths and some flags with its own values. */
SfmOption::SfmOption() {
	/* Output folders. MVStudio gives the real paths of the project. */
	output_directory = "./sfm";
	image_directory = "./images";
	key_directory = "./keys";

	/* Input and output files. The match table name keeps the spelling of the
	 * upstream code; the project always gives the real path. */
	match_table_file = "matche_table.txt";
	bundle_output_file = "bundle.out";
	bundle_output_base = "bundle_";

	/* The full bundle adjustment runs by default. */
	skip_full_bundle = false;

	// Should we fix the focal length for all cameras (set to init_focal_length)?
	/* Off by default, so the focal length can follow the images. */
	fixed_focal_length = false;
	/* Same value as the Bundler default: about a 62 degree field of view for a
	 * 640 pixel wide image. Only used by an image without a focal length. */
	init_focal_length = 532.0;

	// Should we use camera constraints?
	use_camera_constraints = false;

	// Should we add soft constraint on focal lengths to stay near their estimated values
	/* On by default: each focal length is pulled toward its value from the image
	 * list. Without this pull a single camera may drift by tens of percent. */
	constrain_focal = true;
	// The weight for the focal length constraint
	/* The value of the Bundler README. It is soft: a real focal length error of a
	 * few percent still wins over the pull. */
	constrain_focal_weight = 0.0001;

	// Should we estimate radial distortion parameters (2 coefficients) for each camera?
	/* On by default, as in the Bundler README. The terms are held near zero by
	 * set_camera_constraints(). */
	estimate_distortion = true;

	/* Point constraint fields */
	use_point_constraints = false;
	point_constraint_weight = 0.0;

	// Ignore key points too close to the border of an image
	/* 0 keeps every key. A border of a few pixels helps with strong lens
	 * distortion. */
	keypoint_border_width = 0;
	// Ignore key points too close to the bottom of an image
	keypoint_border_bottom = 0;

	// Number of features matches for an image pair to be considered a match
	/* The Bundler default: 16 matches are enough for a usable two-view geometry. */
	min_num_feat_matches = 16;
	// Ray angle threshold
	/* 2 degrees. A smaller angle gives a depth that is too uncertain to be useful. */
	ray_angle_threshold = 2.0;

	// Homography RANSAC params
	/* 256 rounds are enough for a 4 point model with mostly good matches. */
	homography_rounds = 256;
	homography_threshold = 6.0;

	// F-matrix RANSAC params
	/* The fundamental matrix needs more rounds than the homography. */
	fmatrix_rounds = 2048;
	fmatrix_threshold = 9.0;

	// RANSAC threshold for estimating projection matrix
	/* 4 pixels: a tighter test than the epipolar one, because the pose search
	 * already removed most outliers. */
	projection_estimation_threshold = 4.0; 

	/* The outlier threshold of the bundle adjustment is clamped to this range. It
	 * adapts to the error of the model between the two values. */
	min_proj_error_threshold = 8.0;
	max_proj_error_threshold = 16.0;

}
