#include "reconstruction_utils.h"
#include "bundle_adjustment.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

#include "../../3rd_party/mvglib/matrix_driver.h"
#include "../../3rd_party/mvglib/qsort.h"
#include "../../3rd_party/mvglib/triangulate.h"


namespace sfm {

	/* Number of standard deviations used by the outlier test of a camera. */
	constexpr double kNumStdDev = 2.0;

	/* A projection matrix is accepted only if RANSAC finds more inliers than this. */
	constexpr int kMinInliersEstProjection = 6;

	/* A new camera is accepted only when the principal point of its projection
	 * matrix lies inside this fraction of the image size from the centre. */
	constexpr double kMaxPrincipalPointShift = 0.5;


	void initialize_camera_parameters(const ImageData &data, camera_params_t &camera)
	{
		matrix_ident(3, camera.R);
		camera.t[0] = camera.t[1] = camera.t[2] = 0.0;
		camera.f = 0.0;
		camera.k[0] = camera.k[1] = 0.0;

		camera.k_inv[0] = camera.k_inv[2] = camera.k_inv[3] = 0.0;
		camera.k_inv[4] = camera.k_inv[5] = 0.0;
		camera.k_inv[1] = 1.0;

		camera.f_scale = 1.0;
		camera.k_scale = 1.0;

		for (int i = 0; i < NUM_CAMERA_PARAMS; i++) {
			camera.constrained[i] = 0;
			camera.constraints[i] = 0.0;
			camera.weights[i] = 0.0;
		}

		if (data.known_intrinsics) {
			camera.known_intrinsics = 1;
			memcpy(camera.K_known, data.K, 9 * sizeof(double));
			memcpy(camera.k_known, data.k, 5 * sizeof(double));
		}
		else {
			camera.known_intrinsics = 0;
		}
	}


	std::vector<int> refine_camera_parameters(
		const std::vector<easy3d::dvec3> &points,
		const std::vector<easy3d::dvec2> &projs,
		camera_params_t &camera,
		bool adjust_focal,
		bool remove_outliers,
		bool estimate_distortion,
		double min_proj_error_threshold,
		double max_proj_error_threshold)
	{
		const int num_points = (int)points.size();
		int num_points_curr = num_points;
		std::vector<easy3d::dvec3> points_curr(points);
		std::vector<easy3d::dvec2> projs_curr(projs);

		std::vector<int> inliers(num_points);
		for (int i = 0; i < num_points; i++)
			inliers[i] = i;

		/* First refine with the focal length fixed and no distortion. The pose is
		 * usually close to the truth already, so this only cleans the detection
		 * noise before the focal length is allowed to move. */
		camera_refine(points_curr, projs_curr, camera, 0, 0);

		while (true) {
			camera_refine(points_curr, projs_curr, camera,
				adjust_focal ? 1 : 0, estimate_distortion ? 1 : 0);

			if (!remove_outliers)
				break;

			std::vector<double> errors(num_points_curr);
			double error = 0.0;

			for (int i = 0; i < num_points_curr; i++) {
				easy3d::dvec2 pr = sfm_project_final(&camera, points_curr[i], 1,
					estimate_distortion ? 1 : 0);

				double dx = pr.x - projs_curr[i].x;
				double dy = pr.y - projs_curr[i].y;
				double diff = sqrt(dx * dx + dy * dy);

				errors[i] = diff;
				error += diff;
			}

			/* The 95th percentile is a robust estimate of the error of the good
			 * points, which is not pulled up by the outliers. */
			double med = kth_element_copy(num_points_curr,
				static_cast<int>(std::lround(0.95 * num_points_curr)),
				errors.data());

			double threshold = 1.2 * kNumStdDev * med;
			threshold = std::min(std::max(threshold, min_proj_error_threshold), max_proj_error_threshold);

			std::vector<easy3d::dvec3> points_next;
			std::vector<easy3d::dvec2> projs_next;
			std::vector<int> inliers_next;
			points_next.reserve(num_points_curr);
			projs_next.reserve(num_points_curr);
			inliers_next.reserve(num_points_curr);

			for (int i = 0; i < num_points_curr; i++) {
				if (errors[i] < threshold) {
					inliers_next.push_back(inliers[i]);
					points_next.push_back(points_curr[i]);
					projs_next.push_back(projs_curr[i]);
				}
			}

			const int count = (int)inliers_next.size();

			/* When no point was removed, the camera and the inliers agree, and
			 * the loop can stop. */
			if (count == num_points_curr)
				break;

			num_points_curr = count;
			inliers = std::move(inliers_next);
			points_curr = std::move(points_next);
			projs_curr = std::move(projs_next);

			if (count == 0) /* Out of measurements */
				break;
		}

		return inliers;
	}


	/* Split a 3x3 matrix A into K * R, with K upper triangular and R with
	 * orthonormal rows (a rotation, up to the overall sign). */
	static void rq3_upper(const double *A, double *K, double *R) {
		double r2[3] = { A[6], A[7], A[8] };
		double k22 = sqrt(r2[0] * r2[0] + r2[1] * r2[1] + r2[2] * r2[2]);
		if (k22 < 1.0e-12)
			k22 = 1.0e-12;
		for (int i = 0; i < 3; ++i)
			r2[i] /= k22;

		const double k12 = A[3] * r2[0] + A[4] * r2[1] + A[5] * r2[2];
		double r1[3] = { A[3] - k12 * r2[0], A[4] - k12 * r2[1], A[5] - k12 * r2[2] };
		double k11 = sqrt(r1[0] * r1[0] + r1[1] * r1[1] + r1[2] * r1[2]);
		if (k11 < 1.0e-12)
			k11 = 1.0e-12;
		for (int i = 0; i < 3; ++i)
			r1[i] /= k11;

		const double k02 = A[0] * r2[0] + A[1] * r2[1] + A[2] * r2[2];
		double a0[3] = { A[0] - k02 * r2[0], A[1] - k02 * r2[1], A[2] - k02 * r2[2] };
		const double k01 = a0[0] * r1[0] + a0[1] * r1[1] + a0[2] * r1[2];
		double r0[3] = { a0[0] - k01 * r1[0], a0[1] - k01 * r1[1], a0[2] - k01 * r1[2] };
		double k00 = sqrt(r0[0] * r0[0] + r0[1] * r0[1] + r0[2] * r0[2]);
		if (k00 < 1.0e-12)
			k00 = 1.0e-12;
		for (int i = 0; i < 3; ++i)
			r0[i] /= k00;

		K[0] = k00; K[1] = k01; K[2] = k02;
		K[3] = 0.0; K[4] = k11; K[5] = k12;
		K[6] = 0.0; K[7] = 0.0; K[8] = k22;

		memcpy(R + 0, r0, sizeof(double) * 3);
		memcpy(R + 3, r1, sizeof(double) * 3);
		memcpy(R + 6, r2, sizeof(double) * 3);

		/* The rows above are orthonormal, but the matrix can be a reflection.
		 * Negate the last row of R and the last column of K: the product K * R
		 * does not change, and R becomes a rotation. */
		const double det = matrix_determinant3(R);
		if (det < 0.0) {
			for (int i = 0; i < 3; ++i)
				R[6 + i] = -R[6 + i];
			K[2] = -K[2];
			K[5] = -K[5];
			K[8] = -K[8];
		}
	}


	/* Force the intrinsics to have a positive focal length, and recompute the pose
	 * from the projection matrix and the corrected intrinsics. */
	static void fix_intrinsics(double *P, double *K, double *R, double *t) {
		/* Check the parity along the diagonal */
		int neg = (K[0] < 0.0) + (K[4] < 0.0) + (K[8] < 0.0);

		/* If odd parity, negate the intrinsic matrix */
		if ((neg % 2) == 1) {
			matrix_scale(3, 3, K, -1.0, K);
			matrix_scale(3, 4, P, -1.0, P);
		}

		/* Now deal with case of even parity */
		double fix[9];
		matrix_ident(3, fix);
		double tmp[9], tmp2[12];

		if (K[0] < 0.0 && K[4] < 0.0) {
			fix[0] = -1.0;
			fix[4] = -1.0;
		}
		else if (K[0] < 0.0) {
			fix[0] = -1.0;
			fix[8] = -1.0;
		}
		else if (K[4] < 0.0) {
			fix[4] = -1.0;
			fix[8] = -1.0;
		}

		matrix_product(3, 3, 3, 3, K, fix, tmp);
		memcpy(K, tmp, sizeof(double) * 3 * 3);

		double Kinv[9];
		matrix_invert(3, K, Kinv);

		matrix_product(3, 3, 3, 4, Kinv, P, tmp2);

		memcpy(R + 0, tmp2 + 0, sizeof(double) * 3);
		memcpy(R + 3, tmp2 + 4, sizeof(double) * 3);
		memcpy(R + 6, tmp2 + 8, sizeof(double) * 3);

		t[0] = tmp2[3];
		t[1] = tmp2[7];
		t[2] = tmp2[11];
	}


	bool find_and_verify_camera(
		std::vector<easy3d::dvec3> &points_solve,
		std::vector<easy3d::dvec2> &projs_solve,
		double *K, double *R, double *t,
		int image_width, int image_height,
		double proj_estimation_threshold,
		double proj_estimation_threshold_weak,
		std::vector<int> &inliers,
		std::vector<int> &inliers_weak,
		std::vector<int> &outliers)
	{
		const int num_points = (int)points_solve.size();

		/* First, find the projection matrix */
		double P[12];
		int r = -1;

		if (num_points >= 9) {
			r = find_projection_3x4_ransac(num_points,
				points_solve.data(), projs_solve.data(),
				P, 4096,
				proj_estimation_threshold);
		}

		if (r == -1) {
			printf("[FindAndVerifyCamera] Couldn't find projection matrix\n");
			return false;
		}

		if (r <= kMinInliersEstProjection) {
			printf("[FindAndVerifyCamera] Too few inliers to use projection matrix\n");
			return false;
		}

		/* Split the projection matrix into K and R with an RQ decomposition. */
		double KRinit[9], Kinit[9], Rinit[9], tinit[3];
		memcpy(KRinit + 0, P + 0, 3 * sizeof(double));
		memcpy(KRinit + 3, P + 4, 3 * sizeof(double));
		memcpy(KRinit + 6, P + 8, 3 * sizeof(double));

		rq3_upper(KRinit, Kinit, Rinit);

		/* We want our intrinsics to have a certain form */
		fix_intrinsics(P, Kinit, Rinit, tinit);
		matrix_scale(3, 3, Kinit, 1.0 / Kinit[8], Kinit);

		/* Test every pair. A point behind the camera makes the projection
		 * meaningless, so those points are counted separately. */
		auto verify_pose = [&](double *Rcand, double *Kcand, double *tcand) -> bool {
			double Rigid[12] =
			{ Rcand[0], Rcand[1], Rcand[2], tcand[0],
			Rcand[3], Rcand[4], Rcand[5], tcand[1],
			Rcand[6], Rcand[7], Rcand[8], tcand[2] };

			int num_behind = 0;
			for (int j = 0; j < num_points; j++) {
				double p[4] = {
					points_solve[j].x,
					points_solve[j].y,
					points_solve[j].z, 1.0 };
				double q[3], q2[3];

				matrix_product(3, 4, 4, 1, Rigid, p, q);
				matrix_product331(Kcand, q, q2);

				double pimg[2] = { -q2[0] / q2[2], -q2[1] / q2[2] };
				double diff =
					(pimg[0] - projs_solve[j].x) *
					(pimg[0] - projs_solve[j].x) +
					(pimg[1] - projs_solve[j].y) *
					(pimg[1] - projs_solve[j].y);

				diff = sqrt(diff);

				if (diff < proj_estimation_threshold)
					inliers.push_back(j);

				if (diff < proj_estimation_threshold_weak)
					inliers_weak.push_back(j);
				else
					outliers.push_back(j);

				if (q[2] > 0.0)
					num_behind++;  /* Cheirality constraint violated */
			}

			if (num_behind >= 0.9 * num_points) {
				printf("[FindAndVerifyCamera] Error: camera is pointing away from scene\n");
				return false;
			}

			return true;
		};

		/* K is upper triangular, so K[2] and K[5] are the principal point that the
		 * projection matrix needs, in pixels. The pairs were measured with the
		 * origin at the image centre, so the principal point of a normal camera is
		 * close to zero. An offset outside the image is impossible for a real lens,
		 * so the projection matrix is wrong and the image is not added. */
		const double cx = Kinit[2] / Kinit[8];
		const double cy = Kinit[5] / Kinit[8];
		const double max_shift_x = kMaxPrincipalPointShift * (double)image_width;
		const double max_shift_y = kMaxPrincipalPointShift * (double)image_height;

		if (fabs(cx) > max_shift_x || fabs(cy) > max_shift_y) {
			printf("[FindAndVerifyCamera] Error: the principal point is outside the image\n");
			return false;
		}

		if (!verify_pose(Rinit, Kinit, tinit)) {
			printf("[FindAndVerifyCamera] Error: the pose of the camera is rejected\n");
			return false;
		}

		memcpy(K, Kinit, sizeof(double) * 9);
		memcpy(R, Rinit, sizeof(double) * 9);
		memcpy(t, tinit, sizeof(double) * 3);

		return true;
	}


	easy3d::dvec3 triangulate(easy3d::dvec2 p, easy3d::dvec2 q,
		camera_params_t c1, camera_params_t c2,
		double &proj_error, bool &in_front, double &angle)
	{
		double K1[9], K2[9];
		double K1inv[9], K2inv[9];

		get_intrinsics(c1, K1);
		get_intrinsics(c2, K2);

		matrix_invert(3, K1, K1inv);
		matrix_invert(3, K2, K2inv);

		/* Set up the 3D point */
		double proj1[3] = { p.x, p.y, -1.0 };
		double proj2[3] = { q.x, q.y, -1.0 };

		double proj1_norm[3], proj2_norm[3];
		matrix_product(3, 3, 3, 1, K1inv, proj1, proj1_norm);
		matrix_product(3, 3, 3, 1, K2inv, proj2, proj2_norm);

		easy3d::dvec2 p_norm(proj1_norm[0] / proj1_norm[2], proj1_norm[1] / proj1_norm[2]);
		easy3d::dvec2 q_norm(proj2_norm[0] / proj2_norm[2], proj2_norm[1] / proj2_norm[2]);

		/* Undo radial distortion */
		p_norm = undistort_normalized_point(p_norm, c1);
		q_norm = undistort_normalized_point(q_norm, c2);

		/* Compute the angle between the rays */
		angle = compute_ray_angle(p, q, c1, c2);

		/* Put the camera centres in the standard form and triangulate the point. */
		double t1[3];
		double t2[3];
		matrix_product(3, 3, 3, 1, c1.R, c1.t, t1);
		matrix_scale(3, 1, t1, -1.0, t1);
		matrix_product(3, 3, 3, 1, c2.R, c2.t, t2);
		matrix_scale(3, 1, t2, -1.0, t2);

		easy3d::dvec3 pt = ::triangulate(p_norm, q_norm, c1.R, t1, c2.R, t2, &proj_error);

		/* The triangulation returns a squared error in normalized coordinates.
		 * Scale it to pixels with the mean focal length. */
		proj_error = (c1.f + c2.f) * 0.5 * sqrt(proj_error * 0.5);

		/* Check cheirality */
		bool cc1 = check_cheirality(pt, c1);
		bool cc2 = check_cheirality(pt, c2);

		in_front = (cc1 && cc2);

		return pt;
	}

}
