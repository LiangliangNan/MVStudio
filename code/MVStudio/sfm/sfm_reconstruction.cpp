#include "sfm.h"
#include "bundle_adjustment.h"
#include "reconstruction_utils.h"
#include "two_view.h"
#include "progress.h"

#include <easy3d/core/point_cloud.h>
#include <easy3d/util/file_system.h>
#include <easy3d/util/logging.h>
#include <easy3d/util/stop_watch.h>
namespace file_system = easy3d::file_system;

#include "../../3rd_party/mvglib/matrix_driver.h"
#include "../../3rd_party/mvglib/triangulate.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>


	namespace sfm {

	/* Depth of the initial points when the relative pose is unknown. */
	constexpr double kInitialDepth = 3.0;

	/*
	 * Incremental structure from motion. This is a port of Bundle.cpp and
	 * BundleTwo.cpp from Noah Snavely's bundler_sfm project.
	 *
	 * The reconstruction starts from two images and then repeats these steps:
	 *   1. find the image that sees the largest number of existing 3D points;
	 *   2. estimate the pose of that image from those points;
	 *   3. triangulate the tracks that the new image makes visible;
	 *   4. run bundle adjustment on all cameras and all points;
	 *   5. drop points that stayed badly conditioned.
	 */

	void SfM::run_sfm(easy3d::PointCloud* pset) {
		LOG(INFO) << "running SfM..." << std::endl;

		// Seed with a constant so a run repeats.
		srand(1);
		easy3d::StopWatch w;

		/* Set track pointers to -1 */
		for (int i = 0; i < (int)track_data_.size(); i++)
			track_data_[i].extra = -1;
		free_point_slots_.clear();

		const int num_images = num_of_images();
		std::vector<int> added_order(num_images, 0);

		/* One camera slot for each image, even if some images stay unregistered.
		 * One point slot for each track; a track gives at most one 3D point. */
		std::vector<camera_params_t> cameras(num_images);
		const int max_pts = (int)track_data_.size();
		std::vector<easy3d::dvec3> points(max_pts);
		std::vector<easy3d::ivec3> colors(max_pts);
		std::vector<ImageKeyVector> pt_views;

		/* Bootstrap the reconstruction from two images. */
		int i_best = -1, j_best = -1;
		bundle_pick_initial_pair(i_best, j_best, true);

		added_order[0] = i_best;
		added_order[1] = j_best;

		LOG(DETAIL) << "Adjusting cameras " << i_best << " and " << j_best << std::endl;

		int curr_num_pts = setup_initial_camera_pair(i_best, j_best,
			cameras, points, colors, pt_views);

		/* Run sfm for the first time. start_camera = 0 keeps the first camera
		 * fixed, so the gauge (position and scale) is set here. */
		run_bundle_adjustment(curr_num_pts, 2, 0, false,
			cameras, points, added_order, colors, pt_views);
		LOG(DETAIL) << "focal lengths: " << cameras[0].f << ", " << cameras[1].f << std::endl;

		fill_point_cloud(pset, curr_num_pts, points, colors, pt_views);

		// The first points exist. A viewer can look at them from the camera of an image
		// that sees them, and keep that view for the rest of the run.
		if (option_.first_view)
			option_.first_view(image_data_[added_order[0]].image_file, cameras[0]);

		int curr_num_cameras = 2;
		ProgressLogger progress(num_images);

		/* One round adds a group of new cameras, then all their new points.
		 * The loop stops when no image has enough matches to the model. */
		while (curr_num_cameras < num_images) {
			if (progress.is_canceled())
				break;
			progress.notify(curr_num_cameras);

			int max_matches = 0;
			find_camera_with_most_matches(curr_num_cameras, added_order,
				max_matches, pt_views);

			/* Too few matches to the model means the image cannot be placed
			 * reliably, and no other image will do better. */
			if (max_matches < option_.min_num_feat_matches)
				break;

			/* Find all images with 75% of the matches of the maximum. */
			const int nMatches = static_cast<int>(std::lround(0.75 * max_matches));
			std::vector<int> image_set = find_cameras_with_n_matches(nMatches,
				curr_num_cameras, added_order, pt_views);

			const int num_added_images = (int)image_set.size();

			/* Now, throw the new cameras into the mix. A camera whose pose cannot
			 * be solved is marked to stay out of the bundle. */
			int image_count = 0;
			for (int i = 0; i < num_added_images; i++) {
				const int next_idx = image_set[i];
				added_order[curr_num_cameras + image_count] = next_idx;

				bool success = false;
				camera_params_t camera_new = bundle_initialize_image(
					image_data_[next_idx],
					next_idx, curr_num_cameras + image_count,
					points, pt_views, success);

				if (success) {
					cameras[curr_num_cameras + image_count] = camera_new;
					image_count++;
				}
				else {
					image_data_[next_idx].ignore_in_bundle = true;
				}
			}

			curr_num_cameras += image_count;

			curr_num_pts = bundle_adjust_add_all_new_points(curr_num_pts, curr_num_cameras,
				added_order, cameras, points, colors, pt_views);

			if (!option_.skip_full_bundle) {
				/* Run sfm again to update parameters */
				run_bundle_adjustment(curr_num_pts, curr_num_cameras, 0, false,
					cameras, points, added_order, colors, pt_views);

				/* Remove badly conditioned points */
				remove_bad_points(curr_num_pts,
					added_order, cameras, points, colors, pt_views);

				for (int i = 0; i < curr_num_cameras; i++) {
					LOG(DETAIL) << "focal length for image [" << i << "]("
						<< file_system::simple_name(image_data_[added_order[i]].image_file)
						<< "): " << cameras[i].f << " (" << image_data_[added_order[i]].init_focal << ")" << std::endl;
				}
			}

			fill_point_cloud(pset, curr_num_pts, points, colors, pt_views);
		}

		/* Final retriangulation and bundle adjustment. Tracks that were removed
		 * in the last round, or that were ill-conditioned before all cameras
		 * existed, get one more chance with the final cameras. */
		if (!option_.skip_full_bundle && curr_num_pts > 0) {
			curr_num_pts = bundle_adjust_add_all_new_points(curr_num_pts, curr_num_cameras,
				added_order, cameras, points, colors, pt_views);
			run_bundle_adjustment(curr_num_pts, curr_num_cameras, 0, false,
				cameras, points, added_order, colors, pt_views);
			remove_bad_points(curr_num_pts,
				added_order, cameras, points, colors, pt_views);
			fill_point_cloud(pset, curr_num_pts, points, colors, pt_views);
		}

		const double sfm_time = w.elapsed_seconds();

		/* Dump output */
		LOG(DETAIL) << "saving results..." << std::endl;
		w.start();
		dump_output_file(option_.bundle_output_file,
			curr_num_cameras, curr_num_pts,
			added_order, cameras, points, colors, pt_views);

		// The same points as a cloud that a viewer opens, in the folder of the bundle
		// file: <bundle>.ply next to <bundle>.out.
		dump_sparse_points_ply(file_system::replace_extension(option_.bundle_output_file, "ply"),
			curr_num_pts, points, colors, pt_views);

		LOG(DETAIL) << "saving results done. Time: " << w.elapsed_seconds() << std::endl;

		// The parameters of each camera that the reconstruction placed: the focal length, the
		// two radial distortion terms, the rotation (world to camera, row-major) and the
		// camera centre. The line goes to the file of the log.
		for (int i = 0; i < curr_num_cameras; i++) {
			const camera_params_t& cam = cameras[i];
			LOG(FILE) << "camera " << file_system::simple_name(image_data_[added_order[i]].image_file)
				<< ": f = " << cam.f
				<< ", k1 = " << cam.k[0] << ", k2 = " << cam.k[1]
				<< ", R = [" << cam.R[0] << " " << cam.R[1] << " " << cam.R[2] << "; "
				<< cam.R[3] << " " << cam.R[4] << " " << cam.R[5] << "; "
				<< cam.R[6] << " " << cam.R[7] << " " << cam.R[8] << "]"
				<< ", t = (" << cam.t[0] << ", " << cam.t[1] << ", " << cam.t[2] << ")"
				<< std::endl;
		}

		/* Points */
		for (int i = 0; i < curr_num_pts; i++) {
			if (pt_views[i].empty())
				continue; /* Invisible */

			PointData pdata;
			pdata.pos = points[i];
			pdata.color = colors[i];

			for (int j = 0; j < (int)pt_views[i].size(); j++) {
				const int v = pt_views[i][j].first;
				const int vnew = added_order[v];
				pdata.views.push_back(ImageKey(vnew, pt_views[i][j].second));
			}

			point_data_.push_back(pdata);
		}

		LOG(DETAIL) << "setting up matches from bundle-adjusted points..." << std::endl;
		set_matches_from_points();

		LOG(INFO) << "SfM done: " << sfm_time << " seconds" << std::endl;
	}


	/* True when the image already has a camera slot. */
	bool SfM::is_camera_added(int image, int num_cameras,
		const std::vector<int> &added_order) const
	{
		for (int j = 0; j < num_cameras; j++) {
			if (added_order[j] == image)
				return true;
		}
		return false;
	}


	/* Count the tracks of an image that already own a 3D point. */
	int SfM::count_existing_matches(int image,
		const std::vector<ImageKeyVector> &pt_views) const
	{
		int num_existing_matches = 0;

		const std::vector<int> &tracks = image_data_[image].visible_points;
		const int num_tracks = (int)tracks.size();

		for (int j = 0; j < num_tracks; j++) {
			const int tr = tracks[j];
			if (track_data_[tr].extra < 0)
				continue;

			const int pt = track_data_[tr].extra;
			if (pt_views[pt].empty())
				continue;

			num_existing_matches++;
		}

		return num_existing_matches;
	}


	/* Find the camera with the most matches to existing points and write the
	 * count to max_matches. Skips the images that already have a camera and the
	 * images marked as ignored. */
	void SfM::find_camera_with_most_matches(int num_cameras,
		const std::vector<int> &added_order, int &max_matches,
		const std::vector<ImageKeyVector> &pt_views)
	{
		max_matches = 0;
		double top_score = 0.0;

		const int num_images = num_of_images();
		for (int i = 0; i < num_images; i++) {
			if (image_data_[i].ignore_in_bundle)
				continue;
			if (is_camera_added(i, num_cameras, added_order))
				continue;

			const int num_existing_matches = count_existing_matches(i, pt_views);
			const double score = num_existing_matches;
			if (score > top_score) {
				max_matches = num_existing_matches;
				top_score = score;
			}
		}
	}


	/* Find all cameras with at least N matches to existing points. */
	std::vector<int> SfM::find_cameras_with_n_matches(int n,
		int num_cameras, const std::vector<int> &added_order,
		const std::vector<ImageKeyVector> &pt_views)
	{
		std::vector<int> image_set;

		const int num_images = num_of_images();
		for (int i = 0; i < num_images; i++) {
			if (image_data_[i].ignore_in_bundle)
				continue;
			if (is_camera_added(i, num_cameras, added_order))
				continue;

			if (count_existing_matches(i, pt_views) >= n)
				image_set.push_back(i);
		}

		return image_set;
	}


	/* Pick a good initial pair of cameras to bootstrap the reconstruction. The
	 * pair must have many matches and a high inlier ratio of the two-view geometry. */
	void SfM::bundle_pick_initial_pair(int &i_best, int &j_best,
		bool use_init_focal_only)
	{
		const int num_images = num_of_images();
		int max_matches = 0;
		double max_score_2 = 0.0;

		i_best = j_best = -1;
		int i_best_2 = -1;
		int j_best_2 = -1;

		const double SCORE_THRESHOLD = 2.0;

		/* Compute score for each image pair */
		for (int i = 0; i < num_images; i++) {
			if (image_data_[i].ignore_in_bundle)
				continue;

			for (int j = i + 1; j < num_images; j++) {
				if (image_data_[j].ignore_in_bundle)
					continue;

				MatchIndex idx(i, j);

				const int num_matches = get_num_track_matches(i, j);

				const int MATCH_THRESHOLD = 32;
				const double MIN_SCORE = 1.0e-1;
				const int MIN_MATCHES = 80;

				if (num_matches <= MATCH_THRESHOLD)
					continue;

				/* Score = 1 / inlier ratio of the pair. A low ratio means many
				 * matches disagree with the two-view geometry, so the pair is worse. */
				double score = 0.0;
				const double ratio = transforms_[idx].inlier_ratio;
				if (ratio == 0.0)
					score = MIN_SCORE;
				else
					score = 1.0 / ratio;

				/* Compute the primary score */
				if (num_matches > max_matches && score > SCORE_THRESHOLD) {
					max_matches = num_matches;
					i_best = i;
					j_best = j;
				}

				/* Compute the backup score */
				if (num_matches > MIN_MATCHES && score > max_score_2) {
					max_score_2 = score;
					i_best_2 = i;
					j_best_2 = j;
				}
			}
		}

		/* Set track pointers to -1 (get_num_track_matches alters these values) */
		for (int i = 0; i < (int)track_data_.size(); i++)
			track_data_[i].extra = -1;

		if (i_best == -1 && j_best == -1) {
			if (i_best_2 == -1 && j_best_2 == -1) {
				printf("[BundleAdjust] Error: no good camera pairs found!\n");

				if (use_init_focal_only) {
					printf("[BundleAdjust] Trying a backup approach...\n");
					bundle_pick_initial_pair(i_best, j_best, false);
				}
				else {
					printf("[BundleAdjust] Picking first two cameras...\n");
					i_best = 0;
					j_best = 1;
				}
			}
			else {
				i_best = i_best_2;
				j_best = j_best_2;
			}
		}
	}


	/* Set up the initial camera pair and triangulate their matches. The first
	 * camera is put at the origin with an identity rotation. */
	int SfM::setup_initial_camera_pair(int i_best, int j_best,
		std::vector<camera_params_t> &cameras,
		std::vector<easy3d::dvec3> &points,
		std::vector<easy3d::ivec3> &colors,
		std::vector<ImageKeyVector> &pt_views)
	{
		/* Load the keys for the images */
		image_data_[i_best].load_keys();
		image_data_[j_best].load_keys();
		image_data_[i_best].load_key_colors();
		image_data_[j_best].load_key_colors();

		set_matches_from_tracks(i_best, j_best);

		set_tracks(i_best);
		set_tracks(j_best);

		initialize_camera_parameters(image_data_[i_best], cameras[0]);
		initialize_camera_parameters(image_data_[j_best], cameras[1]);
		set_camera_constraints(cameras[0]);
		set_camera_constraints(cameras[1]);

		/* Put first camera at origin: identity rotation and zero translation.
		 * The bundle keeps this camera fixed through start_camera = 0. */
		cameras[0].R[0] = 1.0;  cameras[0].R[1] = 0.0;  cameras[0].R[2] = 0.0;
		cameras[0].R[3] = 0.0;  cameras[0].R[4] = 1.0;  cameras[0].R[5] = 0.0;
		cameras[0].R[6] = 0.0;  cameras[0].R[7] = 0.0;  cameras[0].R[8] = 1.0;

		/* Initialize the positions of the cameras (using constraints, if provided) */
		for (int axis = 0; axis < 3; axis++) {
			if (image_data_[i_best].camera_constrained[axis])
				cameras[0].t[axis] = image_data_[i_best].camera_constraints[axis];
			else
				cameras[0].t[axis] = 0.0;
		}

		cameras[0].f = image_data_[i_best].init_focal;
		cameras[1].f = image_data_[j_best].init_focal;

		bool solved_for_extrinsics = false;
		if (estimate_relative_pose2(i_best, j_best, cameras[0], cameras[1])) {
			solved_for_extrinsics = true;
		}
		else {
			/* Put second camera at origin too */
			cameras[1].R[0] = 1.0;  cameras[1].R[1] = 0.0;  cameras[1].R[2] = 0.0;
			cameras[1].R[3] = 0.0;  cameras[1].R[4] = 1.0;  cameras[1].R[5] = 0.0;
			cameras[1].R[6] = 0.0;  cameras[1].R[7] = 0.0;  cameras[1].R[8] = 1.0;

			for (int axis = 0; axis < 3; axis++) {
				if (image_data_[j_best].camera_constrained[axis])
					cameras[1].t[axis] = image_data_[j_best].camera_constraints[axis];
				else
					cameras[1].t[axis] = 0.0;
			}
		}

		if (option_.constrain_focal) {
			set_focal_constraint(image_data_[i_best], cameras[0]);
			set_focal_constraint(image_data_[j_best], cameras[1]);
		}

		/* Set up the initial 3D points */
		int pt_count = 0;
		MatchIndex list_idx(i_best, j_best);
		std::vector<KeypointMatch> &list = match_table_.match_list(list_idx);

		const int num_matches = (int)list.size();
		for (int i = 0; i < num_matches; i++) {
			const int key_idx1 = list[i].key_idx1;
			const int key_idx2 = list[i].key_idx2;

			const double x_proj = get_key(i_best, key_idx1).x;
			const double y_proj = get_key(i_best, key_idx1).y;

			/* Back project the point to a constant depth, or triangulate the
			 * pair when the relative pose is known. */
			if (!solved_for_extrinsics) {
				const double x_pt = (x_proj / option_.init_focal_length) * kInitialDepth;
				const double y_pt = (y_proj / option_.init_focal_length) * kInitialDepth;
				const double z_pt = kInitialDepth + cameras[0].t[2];

				points[pt_count] = easy3d::dvec3(x_pt, y_pt, z_pt);
			}
			else {
				const double x_proj2 = get_key(j_best, key_idx2).x;
				const double y_proj2 = get_key(j_best, key_idx2).y;

				double error;
				const easy3d::dvec2 p(x_proj, y_proj);
				const easy3d::dvec2 q(x_proj2, y_proj2);

				bool in_front = true;
				double angle = 0.0;
				points[pt_count] = triangulate(p, q, cameras[0], cameras[1],
					error, in_front, angle);

				/* A large reprojection error after triangulation means the
				 * match is probably wrong, so the point is not added. */
				if (error > option_.projection_estimation_threshold)
					continue;
			}

			/* Get the color of the point */
			const unsigned char r = get_key(i_best, key_idx1).r;
			const unsigned char g = get_key(i_best, key_idx1).g;
			const unsigned char b = get_key(i_best, key_idx1).b;
			colors[pt_count] = easy3d::ivec3((int)r, (int)g, (int)b);

			get_key(i_best, key_idx1).extra = pt_count;
			get_key(j_best, key_idx2).extra = pt_count;

			const int track_idx = get_key(i_best, key_idx1).track;
			track_data_[track_idx].extra = pt_count;

			ImageKeyVector views;
			views.push_back(ImageKey(0, key_idx1));
			views.push_back(ImageKey(1, key_idx2));
			pt_views.push_back(views);

			pt_count++;
		}

		match_table_.clear_match(list_idx);

		return pt_count;
	}


	/* Places one new image in the model and refines its pose. Returns the new
	 * camera, or a default camera when the pose fails. */
	camera_params_t SfM::bundle_initialize_image(ImageData &data,
		int image_idx, int camera_idx,
		const std::vector<easy3d::dvec3> &points,
		std::vector<ImageKeyVector> &pt_views,
		bool &success)
	{
		success = true;

		/* Load the keys */
		data.load_keys();
		set_tracks(image_idx);

		/* Connect the new camera to any existing points */
		int num_pts_solve = 0;
		const int num_keys = (int)data.keys.size();
		std::vector<easy3d::dvec3> points_solve(num_keys);
		std::vector<easy3d::dvec2> projs_solve(num_keys);
		std::vector<int> idxs_solve(num_keys);
		std::vector<int> keys_solve(num_keys);

		/* Find the tracks seen by this image */
		std::vector<int> &tracks = data.visible_points;
		const int num_tracks = (int)tracks.size();

		for (int i = 0; i < num_tracks; i++) {
			const int tr = tracks[i];
			if (track_data_[tr].extra < 0)
				continue;

			/* This track corresponds to a point */
			const int pt = track_data_[tr].extra;
			if (pt_views[pt].empty())
				continue;

			const int key = data.visible_keys[i];

			points_solve[num_pts_solve] = points[pt];
			projs_solve[num_pts_solve] = easy3d::dvec2(data.keys[key].x, data.keys[key].y);
			idxs_solve[num_pts_solve] = pt;
			keys_solve[num_pts_solve] = key;
			num_pts_solve++;
		}

		/* Too few known points: skip this image. It may be tried again after
		 * the next round, when the model has more points. */
		if (num_pts_solve < option_.min_num_feat_matches) {
			success = false;
			data.unload_keys();
			return camera_params_t();
		}

		/* Solve for the camera position */
		double Kinit[9], Rinit[9], tinit[3];
		std::vector<int> inliers, inliers_weak, outliers;
		points_solve.resize(num_pts_solve);
		projs_solve.resize(num_pts_solve);
		const bool found = find_and_verify_camera(
			points_solve, projs_solve,
			Kinit, Rinit, tinit,
			data.width(), data.height(),
			option_.projection_estimation_threshold,
			16.0 * option_.projection_estimation_threshold,
			inliers, inliers_weak, outliers);

		if (!found) {
			success = false;
			data.unload_keys();
			return camera_params_t();
		}

		camera_params_t camera_new;
		initialize_camera_parameters(data, camera_new);

		/* Set up the new camera */
		memcpy(camera_new.R, Rinit, 9 * sizeof(double));

		/* find_and_verify_camera() returns the camera centre in tinit.
		 * The bundle stores R*t instead, so convert: t = -R^T * centre. */
		matrix_transpose_product(3, 3, 3, 1, Rinit, tinit, camera_new.t);
		matrix_scale(3, 1, camera_new.t, -1.0, camera_new.t);

		/* Set up the new focal length */
		set_camera_constraints(camera_new);

		if (option_.fixed_focal_length) {
			camera_new.f = option_.init_focal_length;
		}
		else {
			const double init = data.init_focal;
			const double obs = 0.5 * (Kinit[0] + Kinit[4]);

			double ratio;
			if (init > obs) ratio = init / obs;
			else            ratio = obs / init;

			/* Trust the initial focal length when the solved value agrees with it. */
			if (ratio < 1.4) {
				camera_new.f = data.init_focal;
				if (option_.constrain_focal)
					set_focal_constraint(data, camera_new);
			}
			else {
				camera_new.f = 0.5 * (Kinit[0] + Kinit[4]);
			}
		}

		/* Finally, start the bundle adjustment */
		const int num_inliers = (int)inliers_weak.size();

		std::vector<easy3d::dvec3> points_final(num_inliers);
		std::vector<easy3d::dvec2> projs_final(num_inliers);
		std::vector<int> idxs_final(num_inliers);
		std::vector<int> keys_final(num_inliers);

		for (int i = 0; i < num_inliers; i++) {
			points_final[i] = points_solve[inliers_weak[i]];
			projs_final[i] = projs_solve[inliers_weak[i]];
			idxs_final[i] = idxs_solve[inliers_weak[i]];
			keys_final[i] = keys_solve[inliers_weak[i]];
		}

		inliers = refine_camera_parameters(
			points_final, projs_final, camera_new,
			!option_.fixed_focal_length, true,
			option_.estimate_distortion,
			option_.min_proj_error_threshold,
			option_.max_proj_error_threshold);

		/* A camera with fewer than 8 inliers, or with a focal length smaller
		 * than a tenth of the image width, is not usable. */
		if ((int)inliers.size() < 8 || camera_new.f < 0.1 * data.width()) {
			success = false;
			data.unload_keys();
			return camera_params_t();
		}

		/* Point the keys to their corresponding points, so the next bundle
		 * adjustment sees the new views. */
		for (int i = 0; i < (int)inliers.size(); i++) {
			const int inlier_idx = inliers[i];
			data.keys[keys_final[inlier_idx]].extra = idxs_final[inlier_idx];
			pt_views[idxs_final[inlier_idx]].push_back(
				ImageKey(camera_idx, keys_final[inlier_idx]));
		}

		data.load_key_colors();

		return camera_new;
	}


	/* Solve the relative pose of the first camera pair with the five-point
	 * algorithm. The result is written into camera2 only. */
	bool SfM::estimate_relative_pose2(int i1, int i2,
		camera_params_t &camera1,
		camera_params_t &camera2)
	{
		const MatchIndex list_idx(std::min(i1, i2), std::max(i1, i2));
		std::vector<KeypointMatch> &matches = match_table_.match_list(list_idx);

		double K1[9], K2[9];
		get_intrinsics(camera1, K1);
		get_intrinsics(camera2, K2);

		double R0[9], t0[3];
		const int num_inliers = estimate_relative_pose(
			image_data_[i1].keys,
			image_data_[i2].keys,
			matches,
			512,
			0.25 * option_.fmatrix_threshold,
			K1, K2, R0, t0);

		if (num_inliers == 0)
			return false;

		memcpy(camera2.R, R0, sizeof(double) * 9);
		matrix_transpose_product(3, 3, 3, 1, R0, t0, camera2.t);
		matrix_scale(3, 1, camera2.t, -1.0, camera2.t);

		return true;
	}


	/* Triangulate a subtrack from its views. Returns the 3D point and its RMS
	 * reprojection error in pixels through error. */
	easy3d::dvec3 SfM::triangulate_n_views(const ImageKeyVector &views,
		const std::vector<int> &added_order,
		const std::vector<camera_params_t> &cameras,
		double &error)
	{
		const int num_views = (int)views.size();

		std::vector<easy3d::dvec2> pv(num_views);
		std::vector<double> Rs(9 * num_views);
		std::vector<double> ts(3 * num_views);

		for (int i = 0; i < num_views; i++) {
			const int camera_idx = views[i].first;
			const int image_idx = added_order[camera_idx];
			const int key_idx = views[i].second;
			Keypoint &key = get_key(image_idx, key_idx);

			const double p3[3] = { key.x, key.y, 1.0 };

			double K[9], Kinv[9];
			get_intrinsics(cameras[camera_idx], K);
			matrix_invert(3, K, Kinv);

			double p_n[3];
			matrix_product(3, 3, 3, 1, Kinv, p3, p_n);

			// The image rays of the bundle frame point along -Z, so the
			// normalized direction is the negated homogeneous pixel.
			pv[i] = easy3d::dvec2(-p_n[0], -p_n[1]);
			pv[i] = undistort_normalized_point(pv[i], cameras[camera_idx]);

			const camera_params_t &cam = cameras[camera_idx];

			memcpy(Rs.data() + 9 * i, cam.R, 9 * sizeof(double));
			double cam_t[3] = { cam.t[0], cam.t[1], cam.t[2] };
			matrix_product(3, 3, 3, 1, Rs.data() + 9 * i, cam_t, ts.data() + 3 * i);
			matrix_scale(3, 1, ts.data() + 3 * i, -1.0, ts.data() + 3 * i);
		}

		easy3d::dvec3 pt = triangulate_n(num_views, pv.data(), Rs.data(), ts.data(), &error);

		error = 0.0;
		for (int i = 0; i < num_views; i++) {
			const int camera_idx = views[i].first;
			const int image_idx = added_order[camera_idx];
			const int key_idx = views[i].second;
			Keypoint &key = get_key(image_idx, key_idx);

			const easy3d::dvec2 pr = sfm_project_final(cameras.data() + camera_idx, pt,
				1, option_.estimate_distortion ? 1 : 0);

			const double dx = pr.x - key.x;
			const double dy = pr.y - key.y;
			error += dx * dx + dy * dy;
		}

		error = sqrt(error / num_views);

		return pt;
	}

}
