#ifndef _SFM_H_
#define _SFM_H_



#include "sfm_option.h"
#include "image_data.h"
#include "match_table.h"
#include "geometry.h"

#include <string>
#include <vector>


namespace easy3d { class PointCloud; }

namespace sfm {

	/* A pair of image indices. The smaller index comes first in a MatchIndex. */
	typedef std::pair<int, int> ImagePair;

	
	/* Structure from motion of an unordered image set.
	 *
	 * The class runs the incremental Bundler pipeline. One call to apply() does,
	 * in this order:
	 *  1. read the image list (load_image_names);
	 *  2. read the camera constraints, if the option asks for them;
	 *  3. read the match table and drop contradictory matches (load_match_table,
	 *     prune_multiple_matches);
	 *  4. read the SIFT keys (load_keys);
	 *  5. drop keys near the image border, if the option asks for it;
	 *  6. compute the two-view geometry of every image pair
	 *     (compute_geometric_constraints: epipolar geometry, transforms, tracks);
	 *  7. run the incremental reconstruction (run_sfm): pick an initial pair,
	 *     add cameras one by one, triangulate, run bundle adjustment and remove
	 *     bad points and cameras.
	 *
	 * The result is a camera per registered image, a sparse point cloud with the
	 * 3D coordinates and colors, and two bundle files on disk (the output file and
	 * the base file with the state after each round).
	 *
	 * The class keeps all work data in memory. The members at the bottom of this
	 * file hold that data; every helper below works on them.
	 */
	class SfM
	{
	public:
		/* Store the options. No file is read and no work starts here. */
		SfM(SfmOption opt);
		/* Free the point constraints, if they were read. */
		~SfM();

		/* The name of the class, used by the user interface. */
		static std::string title() { return "SfM"; }

		// On return, 'pset' will also be filled with the computed sparse point cloud
		// if pset is not NULL. And meanwhile, the point cloud will also be saved in
		// the file specified by 'SfmOption.bundle_output_file'.
		//
		// The call logs its progress. It returns early, without work, when
		// 'fixed_focal_length' and 'estimate_distortion' are both set: the two
		// options cannot work together.
		void apply(easy3d::PointCloud* pset = nullptr);

	private:

		/* Return the number of images */
		int  num_of_images() const;

		/* Return the number of matches for image pair (img1, img2) */
		int  num_of_matches(int img1, int img2) const;

		/* Get keys */
		/* Return the key with index 'key' of image 'img'. The reference stays valid
		 * until the keys of that image are reloaded. */
		Keypoint& get_key(int img, int key);
		/* Return the number of keys of image 'img'. */
		int num_of_keys(int img);

		// ----------- file management ------------

		/* Read the image list file and create one ImageData per image. The key
		 * directory and the image directory of the options are stored in each
		 * ImageData, so the keys and the image size can be read later. */
		void load_image_names();
		/* Read the match table file: the pairs of images and the key matches of
		 * each pair. */
		void load_match_table();
		/* Read the key file of every image. */
		void load_keys();

		/* Read the camera position constraints (translation only) from a file. */
		void read_camera_constraints(const std::string& file);
		/* Read the 3D point constraints from a file. */
		void read_point_constraints(const std::string& file);

		/* Read the two-view geometry of the image pairs from a cache file. */
		void read_geometric_constraints(const std::string& file);
		/* Write the two-view geometry of the image pairs to a cache file. */
		void write_geometric_constraints(const std::string& file);

		/* Dump an output file containing information about the current state of the scene */
		/* Write one bundle file. 'added_order' maps a camera slot to an image index;
		 * an image that is not registered gets a zero camera. */
		void dump_output_file(const std::string& filename,
			int num_images, int num_cameras, int num_points, int* added_order,
			camera_params_t* cameras, easy3d::dvec3* points, easy3d::ivec3* colors,
			std::vector<ImageKeyVector>& pt_views);

		/* Fill the cloud of the viewer with the points that at least one camera sees. These are
		 * the same points as in the bundle file: a point without views has no result. */
		void fill_point_cloud(easy3d::PointCloud* pset,
			int num_points, easy3d::dvec3* points, easy3d::ivec3* colors,
			std::vector<ImageKeyVector>& pt_views);

		/* Write the sparse points as a colored point cloud, with the same points as the
		 * bundle file. It is the file that a viewer opens, next to the bundle file. */
		void dump_sparse_points_ply(const std::string& filename,
			int num_points, easy3d::dvec3* points, easy3d::ivec3* colors,
			std::vector<ImageKeyVector>& pt_views);

		/* Write points to a ply file */
		/* Write the points as a colored point cloud, for inspection in a viewer. */
		void dump_points_to_ply(const std::string& filename,
			int num_points, int num_cameras,
			easy3d::dvec3* points, easy3d::ivec3* colors, camera_params_t* cameras);


		// ----------- matches  ------------

		/* Drop every match of every image pair. */
		void remove_all_matches();

		/* Create an empty match list for an image pair. */
		void set_match(int img1, int img2);
		/* Drop the match list of an image pair. */
		void remove_match(int img1, int img2);
		/* Return true when the two images have a match list. */
		bool images_match(int img1, int img2);

		/* Prune points that match to multiple targets */
		/* A key may match several keys of another image. Keep the best match only,
		 * so that every key has at most one partner. */
		void prune_multiple_matches();

		/* Make match lists symmetric */
		/* Add the missing reverse match of every match, so that (a, b) and (b, a)
		 * hold the same pairs. */
		void make_match_lists_symmetric();

		/* Remove matches close to the edges of the images */
		void remove_border_matches();
		/* Remove matches close to the bottom edge of the images */
		void remove_bottom_matches();
		/* Remove matches close to the edges of the two given images */
		void remove_border_matches(int img1, int img2, int border_width);
		/* Remove matches close to the bottom edge of the two given images */
		void remove_bottom_matches(int img1, int img2, int border_width);

		/* Use the bundle-adjusted points to create a new set of matches */
		/* A key that sees a 3D point matches the keys of the other images that see
		 * the same point, as long as their reprojection error is under
		 * 'threshold' pixels (0 means every view). */
		void set_matches_from_points(int threshold = 0);

		// ----------- geometric constraints ------------

		/* Compute geometric information about image pairs */
		/* Epipolar geometry, transforms and tracks for every pair. Images with an
		 * index of 'new_image_start' or above are new; older pairs are kept. */
		void compute_geometric_constraints(int new_image_start = 0);

		/* Compute epipolar geometry between all matching images */
		void compute_epipolar_geometry(bool remove_bad_matches, int new_image_start = 0);
		/* Compute epipolar geometry between a given pair of images */
		/* Estimate the fundamental matrix with RANSAC. When 'remove_bad_matches' is
		 * set, matches that disagree with it are dropped. */
		bool compute_epipolar_geometry(int idx1, int idx2, bool remove_bad_matches);

		/* Compute transforms between all matching images */
		void compute_transforms(bool remove_bad_matches, int new_image_start = 0);
		/* Compute a transform between a given pair of images */
		/* Fit a homography or an affine transform, and keep it in 'transforms_'. */
		bool compute_transform(int idx1, int idx2, bool remove_bad_matches);

		/* Compute a set of tracks that explain the matches */
		/* Merge the matches of all images into tracks: one track holds the keys of
		 * the same feature in several images. */
		void compute_tracks(int new_image_start = 0);

		/* Build the tracks of one image. */
		void set_tracks(int image);
		void set_matches_from_tracks(int img1, int img2);		/* Use tracks to setup matches */
		/* Return the number of keys of pair (img1, img2) that share a track. */
		int  get_num_track_matches(int img1, int img2);


		// ----------- bundle adjustment ------------
		/* Run the incremental reconstruction. See the class comment for the steps.
		 * This is the method that fills 'pset' and writes the bundle files. */
		void  run_sfm(easy3d::PointCloud* pset);

		/* Optimize cameras and points, then remove the outliers and repeat.
		 * 'fix_points' keeps the 3D points fixed (camera calibration only).
		 * 'added_order' maps a camera slot to an image index. The S, U, V and W
		 * arrays are work memory of the solver; NULL lets the solver allocate them.
		 * Returns the average reprojection error in pixels. */
		double run_bundle_adjustment(int num_pts, int num_cameras, int start_camera,
			bool fix_points, camera_params_t *init_camera_params,
			easy3d::dvec3 *init_pts, int *added_order, easy3d::ivec3 *colors,
			std::vector<ImageKeyVector> &pt_views, double eps2 = 1.0e-12,
			double *S = NULL, double *U = NULL, double *V = NULL,
			double *W = NULL, bool remove_outliers = true);

		/* Initialize the bundle adjustment procedure (loading an existing
		* model if one exists) */
		void initialize_bundle_adjust(int &num_init_cams,
			int *added_order,
			int *added_order_inv,
			camera_params_t *cameras,
			easy3d::dvec3 *points, easy3d::ivec3 *colors,
			std::vector<ImageKeyVector> &pt_views);

		/* Find the camera with the most matches to existing points */
		/* Return the index of that camera, or -1. 'parent_idx' receives the camera
		 * that shares the matches, and 'max_matches' the number of matches. */
		int find_camera_with_most_matches(int num_cameras, int num_points,
			int *added_order,
			int &parent_idx, int &max_matches,
			const std::vector<ImageKeyVector> &pt_views);

		/* Find all cameras with at least N matches to existing points */
		std::vector<ImagePair> find_cameras_with_n_matches(int n,
			int num_cameras,
			int num_points,
			int *added_order,
			const std::vector<ImageKeyVector> &pt_views);

		/* Triangulate a subtrack */
		/* Return the 3D point that the given views agree on, and its reprojection
		 * error in 'error'. A point behind a camera is rejected. */
		easy3d::dvec3 triangulate_n_views(const ImageKeyVector &views,
			int *added_order, camera_params_t *cameras,
			double &error, bool explicit_camera_centers);

		/* Add new points to the bundle adjustment */
		/* Triangulate the tracks that are not in the model yet and keep the ones
		 * with a small reprojection error and enough views. 'reference_baseline'
		 * sets the smallest accepted parallax. Returns the new number of points. */
		int bundle_adjust_add_all_new_points(int num_points, int num_cameras,
			int *added_order,
			camera_params_t *cameras,
			easy3d::dvec3 *points, easy3d::ivec3 *colors,
			double reference_baseline,
			std::vector<ImageKeyVector> &pt_views,
			double max_reprojection_error = 16.0,
			int min_views = 2);

		/* Remove bad points and cameras from a reconstruction */
		/* Drop points with a large reprojection error or too few views, and
		 * cameras that see too few points. Returns the new number of points. */
		int remove_bad_points_and_cameras(int num_points, int num_cameras,
			int *added_order,
			camera_params_t *cameras,
			easy3d::dvec3 *points, easy3d::ivec3 *colors,
			std::vector<ImageKeyVector> &pt_views);

		/* Pick a good initial pair of cameras to bootstrap the bundle
		* adjustment */
		/* Return the two image indices in 'i_best' and 'j_best' (-1 when no pair is
		 * usable). A good pair has many matches and a wide baseline.
		 * 'use_init_focal_only' tries only the focal lengths from the image list. */
		void bundle_pick_initial_pair(int &i_best, int &j_best,
			bool use_init_focal_only);

		/* Setup the initial camera pair for bundle adjustment */
		/* Triangulate the matches of the pair and return the number of points.
		 * The first camera is fixed at the origin. When the relative pose cannot be
		 * solved, the cameras are put at a fixed depth instead. */
		int setup_initial_camera_pair(int i_best, int j_best,
			double &init_focal_length_0,
			double &init_focal_length_1,
			camera_params_t *cameras,
			easy3d::dvec3 *points, easy3d::ivec3 *colors,
			std::vector<ImageKeyVector> &pt_views);

		/* Initialize an image for bundle adjustment */
		/* Estimate the pose of one image from the 3D points it sees. On success the
		 * pose is refined, the new points are added and 'success_out' (when given)
		 * is set to true. Returns the camera of the image, or a camera with f == 0
		 * when the image cannot be registered. */
		camera_params_t bundle_initialize_image(ImageData &data,
			int image_idx, int camera_idx,
			int num_cameras, int num_points,
			int *added_order, easy3d::dvec3 *points,
			camera_params_t *parent,
			camera_params_t *cameras,
			std::vector<ImageKeyVector> &pt_views,
			bool *success_out = NULL,
			bool refine_cameras_and_points = false);

		/* Set constraints on cameras */
		/* Hold the radial distortion coefficients near zero, so that they stay
		 * usable for the image correction (Bundler's m_distortion_weight). */
		void set_camera_constraints(int cam_idx, camera_params_t *params);
		/* Hold the focal length near the initial value of the image, with the
		 * weight of the option. Without this term each image may drift away. */
		void set_focal_constraint(const ImageData &data, camera_params_t *params);

		/* Refine a set of 3D points */
		/* Move the points to reduce the reprojection error in the given cameras.
		 * Returns the new average error in pixels. */
		double refine_points(int num_points, easy3d::dvec3 *points, easy3d::dvec2 *projs,
			int *pt_idxs, camera_params_t *cameras,
			int *added_order,
			const std::vector<ImageKeyVector> &pt_views,
			camera_params_t *camera_out);

		/* Refine a given camera and the points it observes */
		/* Return the indices of the points that became outliers and were dropped
		 * when 'remove_outliers' is set. */
		std::vector<int> refine_camera_and_points(const ImageData &data,
			int num_points,
			easy3d::dvec3 *points, easy3d::dvec2 *projs,
			int *pt_idxs,
			camera_params_t *cameras,
			int *added_order,
			const std::vector<ImageKeyVector>
			&pt_views,
			camera_params_t *camera_out,
			bool remove_outliers);

		/* Solve the relative pose of two images from their matches, then refine
		 * the two cameras. Returns false when the pose cannot be estimated. */
		bool estimate_relative_pose2(int i1, int i2,
			camera_params_t &camera1,
			camera_params_t &camera2);

	private:
		/* Settings of the run: paths, focal and distortion options, thresholds. */
		SfmOption			option_;

		std::vector<ImageData>	image_data_;	/* Image data */
		/* Per track: the 3D point, its color and the views that see it. The model
		 * of the reconstruction refers to tracks by index. */
		std::vector<PointData>  point_data_;	/* Information about 3D points in the scene */
		/* The candidate 3D features, built from the matches before triangulation. */
		std::vector<TrackData>  track_data_;	/* Information about the detected 3D tracks */

		/* The key matches of every image pair. */
		MatchTable			match_table_;
		/* The fitted homography or affine transform of the matching image pairs. */
		TransformHashMap		transforms_;

		/* Images to use as the initial pair during bundle adjustment */
		int				initial_pair_[2];   

		/* Point constraint fields */
		/* One constrained position per point, or NULL when there are no point
		 * constraints. */
		easy3d::dvec3*	point_constraints_;

	};

}

#endif
