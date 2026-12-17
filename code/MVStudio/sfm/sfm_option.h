#ifndef SFM_OPTION_H
#define SFM_OPTION_H

/*
 * Settings of one SfM run.
 *
 * The defaults follow the recipe of the Bundler README: the focal length is kept
 * near the value read from the image list, and two radial distortion terms are
 * estimated for each camera. SparseReconstruction in MVStudio overrides them.
 */

#include <functional>
#include <string>

#include "camera.h"


struct SfmOption
{
	SfmOption();

	/* Directory that holds the .key files of the SIFT features. */
	std::string		key_directory;

	/* File that lists the images and their sizes and focal lengths. One line per
	 * image: "<path> w: <width> h: <height> f: <focal in pixels>". */
	std::string		list_file;
	/* File with the key matches of every image pair. */
	std::string		match_table_file;
	/* The final bundle file: one camera per image, then the 3D points. */
	std::string		bundle_output_file;

	/* When true, the focal length is never optimized. Every camera without a
	 * focal length from the list gets 'init_focal_length'. This option cannot be
	 * combined with 'estimate_distortion'. Default: false. */
	bool			fixed_focal_length;
	/* The focal length used for an image that has none (in pixels). Default: 532.0. */
	double			init_focal_length;

	/* When true, the camera positions from 'camera_constraint_file' are held.
	 * Default: false. */
	bool			use_camera_constraints;
	std::string		camera_constraint_file;

	/* When true, each focal length is pulled toward its value in the image list.
	 * Default: true. */
	bool			constrain_focal;
	/* Weight of that pull. Default: 0.0001. */
	double			constrain_focal_weight;

	/* When true, two radial distortion terms per camera are optimized. The terms
	 * are held near zero, as the original Bundler does. Default: true. */
	bool			estimate_distortion;

	/* When true, the full bundle adjustment steps are skipped. Useful for a quick
	 * preview. Default: false. */
	bool			skip_full_bundle;

	/* Width in pixels of the border that is ignored. A key closer to the left,
	 * right or top edge is removed. 0 keeps every key. Default: 0. */
	int				keypoint_border_width;
	/* Height in pixels of the bottom border that is ignored. 0 keeps every key.
	 * Default: 0. */
	int				keypoint_border_bottom;

	/* A pair with fewer matches is not used, and an image cannot join the model.
	 * Default: 16. */
	int				min_num_feat_matches;

	/* Smallest angle in degrees between the two rays of a point. A point seen
	 * under a smaller angle has an uncertain depth and is dropped. Default: 2.0. */
	double			ray_angle_threshold;

	/* Number of RANSAC rounds for the homography test. Default: 256. */
	int				homography_rounds;
	/* Distance in pixels below which a match fits the homography. Default: 6.0. */
	double			homography_threshold;

	/* Number of RANSAC rounds for the fundamental matrix. Default: 2048. */
	int				fmatrix_rounds;
	/* Distance in pixels below which a match fits the fundamental matrix. Default: 9.0. */
	double			fmatrix_threshold;

	/* Distance in pixels below which a match fits the projection of a new camera.
	 * Default: 4.0. */
	double			projection_estimation_threshold;

	/* The smallest outlier threshold of the bundle adjustment, in pixels. Default: 8.0. */
	double			min_proj_error_threshold;
	/* The largest outlier threshold of the bundle adjustment, in pixels. Default: 16.0. */
	double			max_proj_error_threshold;

	/* The first view of a viewer. Called once in every run, as soon as the first
	 * points exist: it gives the file of an image and the camera that the
	 * reconstruction placed there. Empty by default. */
	std::function<void(const std::string& image_file, const sfm::camera_params_t& camera)> first_view;
};

#endif // SFM_OPTION_H
