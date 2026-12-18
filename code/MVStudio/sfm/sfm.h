#ifndef SFM_H
#define SFM_H

/*
 * Structure from motion of an unordered image set.
 *
 * The class runs the incremental Bundler pipeline. One call to apply() does, in
 * this order:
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
 *     bad points.
 *
 * The result is a camera per registered image, a sparse point cloud with the 3D
 * coordinates and colors, and two bundle files on disk (the output file and the
 * base file with the state after each round).
 *
 * The implementation is split by pipeline stage:
 *  - sfm.cpp:               entry point and small accessors;
 *  - sfm_io.cpp:            input files, bundle output and viewer cloud;
 *  - sfm_pairwise.cpp:      matches, two-view geometry and tracks;
 *  - sfm_reconstruction.cpp: incremental reconstruction and camera placement;
 *  - sfm_bundle.cpp:        bundle adjustment, point triangulation and pruning.
 */

#include "sfm_option.h"
#include "features.h"
#include "match_table.h"
#include "types.h"

#include <string>
#include <vector>


namespace easy3d { class PointCloud; }

namespace sfm {

	class SfM
	{
	public:
		/* Store the options. No file is read and no work starts here. */
		explicit SfM(SfmOption opt);
		~SfM();

		/* Run the whole pipeline. On return, 'pset' is filled with the computed
		 * sparse point cloud when it is not null, and the bundle file is written.
		 * The call logs its progress. It returns early, without work, when
		 * 'fixed_focal_length' and 'estimate_distortion' are both set. */
		void apply(easy3d::PointCloud* pset = nullptr);

	private:
		/* Return the number of images. */
		int  num_of_images() const;
		/* Return the key with index 'key' of image 'img'. */
		Keypoint& get_key(int img, int key);
		/* Return the number of keys of image 'img'. */
		int num_of_keys(int img);

		// ----------- input and output (sfm_io.cpp) ------------

		/* Read the image list file and create one ImageData per image. */
		void load_image_names();
		/* Read the match table file: the pairs of images and their key matches. */
		void load_match_table();
		/* Read the key file of every image. */
		void load_keys();
		/* Read the camera position constraints (translation only) from a file. */
		void read_camera_constraints(const std::string& file);

		/* Write one bundle file. 'added_order' maps a camera slot to an image index;
		 * an image that is not registered gets a zero camera. */
		void dump_output_file(const std::string& filename,
			int num_cameras, int num_points,
			const std::vector<int>& added_order,
			const std::vector<camera_params_t>& cameras,
			const std::vector<easy3d::dvec3>& points,
			const std::vector<easy3d::ivec3>& colors,
			const std::vector<ImageKeyVector>& pt_views);

		/* Write the sparse points as a colored point cloud, with the same points as
		 * the bundle file. */
		void dump_sparse_points_ply(const std::string& filename,
			int num_points, const std::vector<easy3d::dvec3>& points,
			const std::vector<easy3d::ivec3>& colors,
			const std::vector<ImageKeyVector>& pt_views);

		/* Fill the cloud of the viewer with the points that at least one camera sees. */
		void fill_point_cloud(easy3d::PointCloud* pset,
			int num_points, const std::vector<easy3d::dvec3>& points,
			const std::vector<easy3d::ivec3>& colors,
			const std::vector<ImageKeyVector>& pt_views);

		// ----------- matches, two-view geometry and tracks (sfm_pairwise.cpp) ------------

		/* Drop every match of every image pair. */
		void remove_all_matches();
		/* Create an empty match list for an image pair. */
		void set_match(int img1, int img2);
		/* Drop the match list of an image pair. */
		void remove_match(int img1, int img2);
		/* Return true when the two images have a match list. */
		bool images_match(int img1, int img2);

		/* Keep the best match only, so that every key has at most one partner. */
		void prune_multiple_matches();
		/* Add the missing reverse match of every match. */
		void make_match_lists_symmetric();
		/* Remove matches close to the edges of the images. */
		void remove_border_matches();
		/* Remove matches close to the bottom edge of the images. */
		void remove_bottom_matches();
		void remove_border_matches(int img1, int img2, int border_width);
		void remove_bottom_matches(int img1, int img2, int border_width);

		/* Rebuild the match table from the 3D points. */
		void set_matches_from_points();

		/* Compute epipolar geometry, transforms and tracks for every pair. */
		void compute_geometric_constraints();
		void compute_epipolar_geometry(bool remove_bad_matches);
		bool compute_epipolar_geometry(int idx1, int idx2, bool remove_bad_matches);
		void compute_transforms(bool remove_bad_matches);
		bool compute_transform(int idx1, int idx2, bool remove_bad_matches);

		/* Merge the matches of all images into tracks. */
		void compute_tracks();
		/* Store the track index in every key of an image. */
		void set_tracks(int image);
		/* Rebuild the match list of one pair from the tracks. */
		void set_matches_from_tracks(int img1, int img2);
		/* Return the number of keys of pair (img1, img2) that share a track. */
		int  get_num_track_matches(int img1, int img2);

		// ----------- incremental reconstruction (sfm_reconstruction.cpp) ------------

		/* Run the incremental reconstruction. This fills 'pset' and writes the
		 * bundle files. */
		void run_sfm(easy3d::PointCloud* pset);

		/* True when the image already has a camera slot. */
		bool is_camera_added(int image, int num_cameras,
			const std::vector<int> &added_order) const;
		/* Count the tracks of an image that already own a 3D point. */
		int count_existing_matches(int image,
			const std::vector<ImageKeyVector> &pt_views) const;

		/* Find the camera with the most matches to existing points and write the
		 * count to max_matches. */
		void find_camera_with_most_matches(int num_cameras,
			const std::vector<int> &added_order, int &max_matches,
			const std::vector<ImageKeyVector> &pt_views);

		/* Find all cameras with at least N matches to existing points. */
		std::vector<int> find_cameras_with_n_matches(int n,
			int num_cameras, const std::vector<int> &added_order,
			const std::vector<ImageKeyVector> &pt_views);

		/* Pick a good initial pair of cameras to bootstrap the reconstruction. */
		void bundle_pick_initial_pair(int &i_best, int &j_best,
			bool use_init_focal_only);

		/* Set up the initial camera pair and triangulate their matches. */
		int setup_initial_camera_pair(int i_best, int j_best,
			std::vector<camera_params_t> &cameras,
			std::vector<easy3d::dvec3> &points,
			std::vector<easy3d::ivec3> &colors,
			std::vector<ImageKeyVector> &pt_views);

		/* Estimate the pose of one image from the 3D points it sees. */
		camera_params_t bundle_initialize_image(ImageData &data,
			int image_idx, int camera_idx,
			const std::vector<easy3d::dvec3> &points,
			std::vector<ImageKeyVector> &pt_views,
			bool &success);

		/* Solve the relative pose of two images from their matches. */
		bool estimate_relative_pose2(int i1, int i2,
			camera_params_t &camera1, camera_params_t &camera2);

		/* Triangulate a subtrack from its views. The cameras hold their centres in t. */
		easy3d::dvec3 triangulate_n_views(const ImageKeyVector &views,
			const std::vector<int> &added_order,
			const std::vector<camera_params_t> &cameras,
			double &error);

		// ----------- bundle adjustment (sfm_bundle.cpp) ------------

		/* Optimize cameras and points, then remove outliers and repeat.
		 * Returns the average reprojection error in pixels. */
		double run_bundle_adjustment(int num_pts, int num_cameras, int start_camera,
			bool fix_points, std::vector<camera_params_t> &init_camera_params,
			std::vector<easy3d::dvec3> &init_pts,
			const std::vector<int> &added_order,
			std::vector<easy3d::ivec3> &colors,
			std::vector<ImageKeyVector> &pt_views, double eps2 = 1.0e-12,
			bool remove_outliers = true);

		/* Triangulate the tracks that are not in the model yet. */
		int bundle_adjust_add_all_new_points(int num_points, int num_cameras,
			const std::vector<int> &added_order,
			const std::vector<camera_params_t> &cameras,
			std::vector<easy3d::dvec3> &points,
			std::vector<easy3d::ivec3> &colors,
			std::vector<ImageKeyVector> &pt_views,
			double max_reprojection_error = 16.0,
			int min_views = 2);

		/* Release the keys and track of a point, clear its views, and mark its
		 * slot free for a later triangulation. */
		void release_point(int idx,
			const std::vector<int> &added_order,
			std::vector<easy3d::ivec3> &colors,
			std::vector<ImageKeyVector> &pt_views);

		/* Drop points whose largest ray angle is too small. */
		int remove_bad_points(int num_points,
			const std::vector<int> &added_order,
			const std::vector<camera_params_t> &cameras,
			const std::vector<easy3d::dvec3> &points,
			std::vector<easy3d::ivec3> &colors,
			std::vector<ImageKeyVector> &pt_views);

		/* Hold the radial distortion coefficients near zero. */
		void set_camera_constraints(camera_params_t &params);
		/* Hold the focal length near the initial value of the image. */
		void set_focal_constraint(const ImageData &data, camera_params_t &params);

	private:
		SfmOption				option_;
		std::vector<ImageData>	image_data_;
		std::vector<PointData>	point_data_;
		std::vector<TrackData>	track_data_;
		MatchTable				match_table_;
		TransformHashMap		transforms_;
		std::vector<int>		free_point_slots_;	// point slots freed by release_point()
	};

}

#endif // SFM_H
