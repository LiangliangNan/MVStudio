#include "sfm.h"
#include "bundle_adjustment.h"
#include "reconstruction_utils.h"

#include <easy3d/util/logging.h>
#include <easy3d/util/stop_watch.h>

#include "../../3rd_party/mvglib/matrix_driver.h"
#include "../../3rd_party/mvglib/qsort.h"

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdio>
#include <vector>


namespace sfm {

	/* Number of standard deviations used by the outlier test of a camera. */
	constexpr double kNumStdDev = 2.0;

	/* Smallest number of points that the bundle adjustment can work with. */
	constexpr int kMinPoints = 20;

	constexpr double kRadToDeg = 180.0 / 3.14159265358979323846;


	/* Release the keys and track of a point, clear its views, and mark its slot
	 * free. A later triangulation can reuse the slot. */
	void SfM::release_point(int idx,
		const std::vector<int> &added_order,
		std::vector<easy3d::ivec3> &colors,
		std::vector<ImageKeyVector> &pt_views)
	{
		for (const ImageKey &view : pt_views[idx]) {
			Keypoint &key = get_key(added_order[view.first], view.second);
			key.extra = -1;
			if (key.track >= 0 && track_data_[key.track].extra == idx)
				track_data_[key.track].extra = -1;
		}

		pt_views[idx].clear();
		colors[idx] = easy3d::ivec3(0x0, 0x0, 0xff);
		free_point_slots_.push_back(idx);
	}


	/* Runs bundle adjustment on all cameras and points and removes outliers.
	 * Returns the mean reprojection error in pixels. Updates the cameras, the
	 * points and pt_views in place. A removed point gets an empty view list, and
	 * its keys get extra = -2. */
	double SfM::run_bundle_adjustment(int num_pts, int num_cameras, int start_camera,
		bool fix_points, std::vector<camera_params_t> &init_camera_params,
		std::vector<easy3d::dvec3> &init_pts,
		const std::vector<int> &added_order,
		std::vector<easy3d::ivec3> &colors,
		std::vector<ImageKeyVector> &pt_views, double eps2, bool remove_outliers)
	{
		int num_outliers = 0;
		int total_outliers = 0;
		double dist_total = 0.0;
		int num_dists = 0;

		std::vector<int> remap(num_pts);
		std::vector<easy3d::dvec3> nz_pts(num_pts);

		do {
			if (num_pts - total_outliers < kMinPoints) {
				printf("[RunSFM] Too few points remaining, exiting!\n");
				fflush(stdout);
				dist_total = DBL_MAX;
				break;
			}

			/* Set up the vmask and projections.
			 * vmask[i * num_cameras + c] is 1 when point i is visible in camera c.
			 * projections holds the observed pixel of every visible pair, x then y. */
			int num_projections = 0;
			for (int i = 0; i < num_pts; i++)
				num_projections += (int)pt_views[i].size();

			std::vector<char> vmask(num_pts * num_cameras, 0);
			std::vector<double> projections(2 * num_projections, 0.0);

			int arr_idx = 0;
			int nz_count = 0;
			for (int i = 0; i < num_pts; i++) {
				const int num_views = (int)pt_views[i].size();

				if (num_views > 0) {
					for (int j = 0; j < num_views; j++) {
						const int c = pt_views[i][j].first;
						const int v = added_order[c];
						const int k = pt_views[i][j].second;

						vmask[nz_count * num_cameras + c] = 1;

						projections[2 * arr_idx + 0] = get_key(v, k).x;
						projections[2 * arr_idx + 1] = get_key(v, k).y;

						arr_idx++;
					}

					/* Points without a view are skipped, so remap[] maps an input
					 * index to a compact index (or -1). The solver only sees the
					 * compact array nz_pts. */
					remap[i] = nz_count;
					nz_pts[nz_count] = init_pts[i];
					nz_count++;
				}
				else {
					remap[i] = -1;
				}
			}

			dist_total = 0.0;
			num_dists = 0;

			const bool fixed_focal = option_.fixed_focal_length;

			easy3d::StopWatch w;
			bundle_adjustment(nz_count, num_cameras, start_camera, vmask, projections,
				fixed_focal ? 0 : 1,
				option_.estimate_distortion ? 1 : 0, 1,
				init_camera_params, nz_pts,
				option_.constrain_focal ? 1 : 0,
				fix_points ? 1 : 0, eps2);

			LOG(DETAIL) << "bundle adjustment took " << w.elapsed_seconds() << " seconds" << std::endl;

			/* Check for outliers */
			std::vector<int> outliers;

			for (int i = 0; i < num_cameras; i++) {
				ImageData &data = image_data_[added_order[i]];

				double K[9] = { init_camera_params[i].f, 0.0, 0.0,
					0.0, init_camera_params[i].f, 0.0,
					0.0, 0.0, 1.0 };

				/* Compute inverse distortion parameters. The bundle stores the
				 * coefficients that distort the ideal point. To undistort a photo
				 * we need the opposite polynomial, so fit it in the radius range
				 * that the image covers. */
				if (option_.estimate_distortion) {
					double *k = init_camera_params[i].k;
					double k_dist[6] = { 0.0, 1.0, 0.0, k[0], 0.0, k[1] };
					const double w_2 = 0.5 * data.width();
					const double h_2 = 0.5 * data.height();
					const double max_radius =
						sqrt(w_2 * w_2 + h_2 * h_2) / init_camera_params[i].f;

					invert_distortion(6, 6, 0.0, max_radius,
						k_dist, init_camera_params[i].k_inv);
				}

				if (data.known_intrinsics) {
					double *k = init_camera_params[i].k_known;
					double k_dist[8] =
					{ 0.0, 1.0, 0.0, k[0], 0.0, k[1], 0.0, k[4] };
					const double w_2 = 0.5 * data.width();
					const double h_2 = 0.5 * data.height();
					const double max_radius =
						sqrt(w_2 * w_2 + h_2 * h_2) /
						init_camera_params[i].K_known[0];

					invert_distortion(8, 6, 0.0, max_radius, k_dist,
						init_camera_params[i].k_inv);
				}

				const int num_keys = num_of_keys(added_order[i]);

				int num_pts_proj = 0;
				for (int j = 0; j < num_keys; j++) {
					if (get_key(added_order[i], j).extra >= 0)
						num_pts_proj++;
				}

				std::vector<double> dists(num_pts_proj, 0.0);
				int pt_count = 0;

				for (std::vector<Keypoint>::iterator iter = image_data_[added_order[i]].keys.begin();
					iter != image_data_[added_order[i]].keys.end(); iter++) {
					const Keypoint &key = *iter;

					if (key.extra >= 0) {
						double b[3], pr[2];
						const int pt_idx = key.extra;

						b[0] = nz_pts[remap[pt_idx]].x;
						b[1] = nz_pts[remap[pt_idx]].y;
						b[2] = nz_pts[remap[pt_idx]].z;

						sfm_project_rd(&(init_camera_params[i]), K,
							init_camera_params[i].k,
							init_camera_params[i].R, init_camera_params[i].t, b, pr,
							option_.estimate_distortion, true);

						const double dx = pr[0] - key.x;
						const double dy = pr[1] - key.y;
						const double dist = sqrt(dx * dx + dy * dy);

						dist_total += dist;
						num_dists++;

						dists[pt_count] = dist;
						pt_count++;
					}
				}

				/* Estimate the 80th percentile of the distances and use it as the
				 * outlier threshold. The result is clamped to the range given by
				 * the options. */
				const double med = kth_element_copy(num_pts_proj,
					static_cast<int>(std::lround(0.8 * num_pts_proj)),
					dists.data());

				double thresh = 1.2 * kNumStdDev * med;
				thresh = std::min(std::max(thresh, option_.min_proj_error_threshold), option_.max_proj_error_threshold);

				pt_count = 0;
				for (int j = 0; j < num_keys; j++) {
					const int pt_idx = get_key(added_order[i], j).extra;
					if (pt_idx < 0)
						continue;

					if (dists[pt_count] > thresh) {
						/* Remove this point from consideration */
						bool found = false;
						for (int k = 0; k < (int)outliers.size(); k++) {
							if (outliers[k] == pt_idx) {
								found = true;
								break;
							}
						}
						if (!found)
							outliers.push_back(pt_idx);
					}
					pt_count++;
				}
			}

			if (num_dists > 0)
				LOG(DETAIL) << "mean reprojection error: " << (dist_total / num_dists)
				            << " px (" << num_dists << " projections)" << std::endl;

			/* Remove outlying points */
			if (remove_outliers) {
				for (int i = 0; i < (int)outliers.size(); i++)
					release_point(outliers[i], added_order, colors, pt_views);

				num_outliers = (int)outliers.size();
				total_outliers += num_outliers;

				LOG(DETAIL) << "removing " << num_outliers << " outliers" << std::endl;
			}

			/* Copy the optimised points back to the caller's array. */
			for (int i = 0; i < num_pts; i++) {
				if (remap[i] != -1)
					init_pts[i] = nz_pts[remap[i]];
			}

			/* With remove_outliers the camera is solved again on the remaining
			 * points, until one round removes nothing. */
			if (!remove_outliers)
				break;

		} while (num_outliers > 0);

		return dist_total / num_dists;
	}


	/* Triangulate the tracks that the registered cameras see but that own no 3D
	 * point yet. Returns the new number of points. */
	int SfM::bundle_adjust_add_all_new_points(int num_points, int num_cameras,
		const std::vector<int> &added_order,
		const std::vector<camera_params_t> &cameras,
		std::vector<easy3d::dvec3> &points,
		std::vector<easy3d::ivec3> &colors,
		std::vector<ImageKeyVector> &pt_views,
		double max_reprojection_error, int min_views)
	{
		std::vector<int> track_idxs;
		std::vector<ImageKeyVector> new_tracks;

		const int num_tracks_total = (int)track_data_.size();
		std::vector<int> tracks_seen(num_tracks_total, -1);

		/* Gather up the projections of all the new tracks */
		for (int i = 0; i < num_cameras; i++) {
			const int image_idx1 = added_order[i];
			const int num_keys = num_of_keys(image_idx1);

			for (int j = 0; j < num_keys; j++) {
				Keypoint &key = get_key(image_idx1, j);

				if (key.track == -1)
					continue;  /* Key belongs to no track */

				if (key.extra != -1)
					continue;  /* Key is outlier or has already been added */

				const int track_idx = key.track;

				/* Check if this track is already associated with a point */
				if (track_data_[track_idx].extra != -1)
					continue;

				/* Check if we've seen this track */
				const int seen = tracks_seen[track_idx];

				if (seen == -1) {
					/* We haven't yet seen this track, create a new track.
					 * tracks_seen maps a track id to its entry in new_tracks. */
					tracks_seen[track_idx] = (int)new_tracks.size();

					ImageKeyVector track;
					track.push_back(ImageKey(i, j));
					new_tracks.push_back(track);
					track_idxs.push_back(track_idx);
				}
				else {
					new_tracks[seen].push_back(ImageKey(i, j));
				}
			}
		}

		/* Now for each (sub) track, triangulate to see if the track is consistent */
		int pt_count = num_points;

		int num_ill_conditioned = 0;
		int num_high_reprojection = 0;
		int num_cheirality_failed = 0;
		int num_added = 0;

		const int num_tracks = (int)new_tracks.size();
		for (int i = 0; i < num_tracks; i++) {
			const int num_views = (int)new_tracks[i].size();

			if (num_views < min_views)
				continue;  /* Not enough views */

			/* Check if at least two cameras fix the position of the point */
			bool conditioned = false;
			for (int j = 0; j < num_views; j++) {
				for (int k = j + 1; k < num_views; k++) {
					const int camera_idx1 = new_tracks[i][j].first;
					const int image_idx1 = added_order[camera_idx1];
					const int key_idx1 = new_tracks[i][j].second;

					const int camera_idx2 = new_tracks[i][k].first;
					const int image_idx2 = added_order[camera_idx2];
					const int key_idx2 = new_tracks[i][k].second;

					Keypoint &key1 = get_key(image_idx1, key_idx1);
					Keypoint &key2 = get_key(image_idx2, key_idx2);

					const easy3d::dvec2 p(key1.x, key1.y);
					const easy3d::dvec2 q(key2.x, key2.y);

					const double angle = compute_ray_angle(p, q,
						cameras[camera_idx1],
						cameras[camera_idx2]);

					/* Check that the angle between the rays is large enough.
					 * A small angle means the two rays cross far away, so the
					 * depth is ill-conditioned (the point can be a ghost). */
					if (angle * kRadToDeg >= option_.ray_angle_threshold)
						conditioned = true;
				}
			}

			if (!conditioned) {
				num_ill_conditioned++;
				continue;
			}

			double error;
			const easy3d::dvec3 pt = triangulate_n_views(new_tracks[i], added_order, cameras,
				error);

			if (std::isnan(error) || error > max_reprojection_error) {
				num_high_reprojection++;
				continue;
			}

			/* Every view must see the point in front of the camera. */
			bool all_in_front = true;
			for (int j = 0; j < num_views; j++) {
				const int camera_idx = new_tracks[i][j].first;
				if (!check_cheirality(pt, cameras[camera_idx])) {
					all_in_front = false;
					break;
				}
			}

			if (!all_in_front) {
				num_cheirality_failed++;
				continue;
			}

			/* All tests succeeded, so let's add the point. The colour comes
			 * from the key in the first view of the track. Reuse a freed slot
			 * when one exists, so a track can create more than one point over
			 * time without growing the point arrays. */
			int pt_idx;
			if (free_point_slots_.empty()) {
				pt_idx = pt_count;
				pt_views.push_back(new_tracks[i]);
				pt_count++;
			}
			else {
				pt_idx = free_point_slots_.back();
				free_point_slots_.pop_back();
				pt_views[pt_idx] = new_tracks[i];
			}
			points[pt_idx] = pt;

			const int camera_idx = new_tracks[i][0].first;
			const int image_idx = added_order[camera_idx];
			const int key_idx = new_tracks[i][0].second;

			const unsigned char r = get_key(image_idx, key_idx).r;
			const unsigned char g = get_key(image_idx, key_idx).g;
			const unsigned char b = get_key(image_idx, key_idx).b;
			colors[pt_idx] = easy3d::ivec3((int)r, (int)g, (int)b);

			/* Set the point index on the keys */
			for (int j = 0; j < num_views; j++) {
				const int view_camera = new_tracks[i][j].first;
				const int view_image = added_order[view_camera];
				const int view_key = new_tracks[i][j].second;
				get_key(view_image, view_key).extra = pt_idx;
			}

			const int track_idx = track_idxs[i];
			track_data_[track_idx].extra = pt_idx;

			num_added++;
		}

		LOG(DETAIL) << "added " << num_added << " new points (ill-conditioned: "
			<< num_ill_conditioned << ", bad reprojections: " << num_high_reprojection
			<< ", failed cheirality: " << num_cheirality_failed << ")" << std::endl;

		return pt_count;
	}


	/* Remove the points whose largest ray angle is below half of the option
	 * ray_angle_threshold. Returns the number of removed points. */
	int SfM::remove_bad_points(int num_points,
		const std::vector<int> &added_order,
		const std::vector<camera_params_t> &cameras,
		const std::vector<easy3d::dvec3> &points,
		std::vector<easy3d::ivec3> &colors,
		std::vector<ImageKeyVector> &pt_views)
	{
		int num_pruned = 0;

		for (int i = 0; i < num_points; i++) {
			double pos[3] = { points[i].x, points[i].y, points[i].z };
			const int num_views = (int)pt_views[i].size();

			if (num_views == 0)
				continue;

			double max_angle = 0.0;
			for (int j = 0; j < num_views; j++) {
				const int v1 = pt_views[i][j].first;

				double t1[3] = { cameras[v1].t[0], cameras[v1].t[1], cameras[v1].t[2] };
				double r1[3];
				matrix_diff(3, 1, 3, 1, pos, t1, r1);
				double norm = matrix_norm(3, 1, r1);
				matrix_scale(3, 1, r1, 1.0 / norm, r1);

				for (int k = j + 1; k < num_views; k++) {
					const int v2 = pt_views[i][k].first;

					double t2[3] = { cameras[v2].t[0], cameras[v2].t[1], cameras[v2].t[2] };
					double r2[3];
					matrix_diff(3, 1, 3, 1, pos, t2, r2);
					norm = matrix_norm(3, 1, r2);
					matrix_scale(3, 1, r2, 1.0 / norm, r2);

					double dot;
					matrix_product(1, 3, 3, 1, r1, r2, &dot);

					dot = std::min(std::max(dot, -1.0 + 1.0e-8), 1.0 - 1.0e-8);
					const double angle = acos(dot);

					if (angle > max_angle)
						max_angle = angle;
				}
			}

			/* Too narrow a triangle: the point may sit at a wrong depth. */
			if (max_angle * kRadToDeg < 0.5 * option_.ray_angle_threshold) {
				release_point(i, added_order, colors, pt_views);
				num_pruned++;
			}
		}

		LOG(DETAIL) << "pruned " << num_pruned << " points" << std::endl;

		return num_pruned;
	}


	/* Hold the two radial distortion terms near zero, as Bundler does. */
	void SfM::set_camera_constraints(camera_params_t &params) {
		if (!option_.estimate_distortion)
			return;

		params.constrained[7] = 1;
		params.constrained[8] = 1;
		params.constraints[7] = 0.0;
		params.constraints[8] = 0.0;
		params.weights[7] = 1.0e2;
		params.weights[8] = 1.0e2;
	}


	/* Hold the focal length near its initial value. */
	void SfM::set_focal_constraint(const ImageData &data, camera_params_t &params) {
		if (option_.constrain_focal_weight <= 0.0 || data.init_focal <= 0.0)
			return;

		params.constrained[6] = 1;
		params.constraints[6] = data.init_focal;
		params.weights[6] = option_.constrain_focal_weight;
	}

}
