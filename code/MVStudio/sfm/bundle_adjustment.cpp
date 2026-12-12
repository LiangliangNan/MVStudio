/*
 * Bundle adjustment and camera geometry helpers.
 *
 * The file has two parts.
 *
 * Part 1 (this block): the wrapper of the SBA library. It packs the cameras and
 *   the 3D points into one parameter vector, hands the reprojection routine to
 *   sba_motstr_levmar() and copies the refined values back. It also holds the
 *   projection routines that SBA calls.
 *
 * Part 2 (after the second group of includes): the per-camera refinement with
 *   cminpack (lmdif), the camera initialisation, the projection-matrix search for
 *   a new camera, and the two-view triangulation of a point.
 *
 * Conventions used everywhere in this file:
 *  - A camera rotates the world by R and translates by t, so a point b gives
 *    b_cam = R * b + t. The camera looks along -Z.
 *  - When 'explicit_camera_centers' is set, t holds the camera center C and a
 *    point gives b_cam = R * (b - C).
 *  - The image point is p = (-b_cam.x / b_cam.z, -b_cam.y / b_cam.z) * f.
 *  - f is in pixels. k[0] and k[1] are the two radial distortion coefficients of
 *    the forward model p = p * (1 + k0 * r^2 + k1 * r^4), with r measured in
 *    units of 1 / f.
 *  - Image coordinates follow Bundler: the origin is the image center and the
 *    y axis points up.
 */

#include <cstring>
#include "bundle_adjustment.h"
#include <algorithm>
#include "../../3rd_party/mvglib/matrix_driver.h"
#include "../../3rd_party/sba/sba.h"



/* Scale the focal length and the distortion before SBA sees them. SBA works
 * better when every parameter is close to 1, so the focal length is divided by
 * 1000 (f_scale) and the distortion is multiplied by 5 (k_scale). The scales are
 * undone after the solve. */
#define TEST_FOCAL

/* Number of standard deviations used by the outlier test of a camera. */
#define NUM_STDDEV			2.0 // 3.0 // 6.0

/* Number of bins of the error histogram that is built for the log. */
#define NUM_ERROR_BINS			10

/* A projection matrix is accepted only if RANSAC finds more inliers than this. */
#define MIN_INLIERS_EST_PROJECTION	6 /* 7 */ /* 30 */ /* This constant needs adjustment */



namespace sfm {


	/* The context that SBA passes back to the projection routine. All pointers
	 * point into the arrays of bundle_adjustment(). */
	typedef struct {
		int num_cameras;               /* Number of cameras */
		int num_points;                /* Number of points */
		int num_params_per_camera;     /* Number of parameters for each camera */

		int est_focal_length;          /* Should the focal length be estimated? */
		int const_focal_length;        /* Is the focal length constant for all
							 * cameras? */
		int explicit_camera_centers;   /* Are the camera centers explicit? */
		int estimate_distortion;       /* Apply undistortion? */

		camera_params_t global_params;
		camera_params_t *init_params;  /* Initial camera parameters */

		easy3d::dvec3 *points;
	} sfm_global_t;




	/* State shared with the residual routine of cminpack. cminpack has no user
	 * pointer in the interface we use, so the data lives in these file globals.
	 * Only one camera is refined at a time, so this is safe. */
	static int global_num_points = 0;
	static sfm_global_t *global_params = NULL;
	static easy3d::dvec3 *global_points = NULL;
	static easy3d::dvec2 *global_projections = NULL;
	static int global_constrain_focal = 0;
	static double global_init_focal = 0.0;
	static double global_constrain_focal_weight = 0.0;
	static double global_constrain_rd_weight = 0.0;
	static int global_round = 0;



	/* Reprojection routine for the iterative refinement of a single camera
	 * (camera_refine below), not for SBA. j is 0, i is the point index, x is the
	 * 7 or 9 camera parameters, bi the 3D point and xij the image point.
	 *
	 * The parameter vector x is: [ t0 t1 t2 | w0 w1 w2 | f | k0 k1 ].
	 * t is the camera center, w the rotation correction (axis * angle) applied to
	 * the rotation of the camera, f the focal length and k the radial distortion. */
	static void sfm_project_point(int j, int i, double *aj, double *bi,
		double *xij, void *adata)
	{
		sfm_global_t *globs = (sfm_global_t *)adata;

		double K[9] =
		{ 1.0, 0.0, 0.0,
		0.0, 1.0, 0.0,
		0.0, 0.0, 1.0 };

		double *w, *dt;

		/* Compute intrinsics */
		if (!globs->est_focal_length) {
			K[0] = K[4] = globs->init_params[j].f; // globs->global_params.f;
		}
		else if (globs->const_focal_length) {
			printf("Error: case of constant focal length "
				"has not been implemented.\n");
			K[0] = K[4] = globs->global_params.f;
		}
		else {
			K[0] = K[4] = aj[6];
		}

		/* Split the parameter vector: translation (camera center), rotation
		 * correction and, after them, the focal length and the distortion. */
		dt = aj + 0;
		w = aj + 3;

#ifdef COLIN_HACK
		w[0] = w[1] = w[2] = 0.0;
		dt[2] = 0.0;
#endif

		if (globs->estimate_distortion == 0) {
			/* Pinhole camera: only the rotation changes. */
			sfm_project(globs->init_params + j, K, w, dt, bi, xij,
				globs->explicit_camera_centers);
		}
		else {
			/* Strong lens: rotate first, then add the radial distortion. */
			double Rnew[9];
			rot_update(globs->init_params->R, w, Rnew);
			sfm_project_rd(globs->init_params + j, K, aj + 7,
				Rnew, dt, bi, xij, 1, globs->explicit_camera_centers);
		}
	}


	/* Residual routine for lmdif: refine the pose, the focal length and the
	 * distortion of one camera with the 3D points fixed.
	 *
	 * fvec holds two residuals (dx, dy) per point, then the constraint residuals:
	 * one for the focal length and, when the distortion is estimated, one for each
	 * distortion coefficient. The constraint residuals are zero when the value
	 * equals its target, so they simply pull the value back to that target.
	 *
	 * cminpack calls this with iflag == 0 at the start of each iteration, which is
	 * where the running sums are reset. */
	void camera_refine_residual(const int *m, const int *n,
		double *x, double *fvec, int *iflag)
	{
		int i;
		double error = 0.0, error2 = 0.0;

		for (i = 0; i < global_num_points; i++) {
			double pt[3] = { 
				global_points[i].x,
				global_points[i].y,
				global_points[i].z };

			double proj[2], dx, dy;

			sfm_project_point(0, i, x, pt, proj, (void *)global_params);

			dx = global_projections[i].x - proj[0];
			dy = global_projections[i].y - proj[1];

			fvec[2 * i + 0] = dx;
			fvec[2 * i + 1] = dy;

			if (*iflag == 0) {
				error += dx * dx + dy * dy;
				error2 += sqrt(dx * dx + dy * dy);
			}
		}

		/* Soft constraint on the focal length: the residual grows with the
		 * distance from the initial focal length. The weight is scaled by the number
		 * of points, so the constraint keeps the same strength relative to the data
		 * when the number of points changes. */
		if (global_constrain_focal == 1) {
			double focal_diff = global_init_focal - x[6];
			fvec[2 * global_num_points] =
				global_constrain_focal_weight * focal_diff;

			if (global_params->estimate_distortion) {
				fvec[2 * global_num_points + 1] =
					-global_constrain_rd_weight * x[7];
				fvec[2 * global_num_points + 2] =
					-global_constrain_rd_weight * x[8];
			}
		}
		else if (global_params->estimate_distortion) {
			fvec[2 * global_num_points + 0] =
				-global_constrain_rd_weight * x[7];
			fvec[2 * global_num_points + 1] =
				-global_constrain_rd_weight * x[8];
		}

		if (*iflag == 0) {
			if (global_params->estimate_distortion) {
				// 			printf("  Round[%d]: RMS error = %0.8f [%0.8f], "
				// 				"f = %0.3f; %0.3e %0.3e\n",
				// 				global_round, sqrt(error / global_num_points),
				// 				error2 / global_num_points, x[6], x[7], x[8]);
			}
			else {
				if (global_params->est_focal_length) {
					// 				printf("  Round[%d]: RMS error = %0.8f [%0.8f], f = %0.3f\n",
					// 					global_round, sqrt(error / global_num_points),
					// 					error2 / global_num_points, x[6]);
				}
				else {
					// 				printf("  Round[%d]: RMS error = %0.8f [%0.8f]\n",
					// 					global_round, sqrt(error / global_num_points),
					// 					error2 / global_num_points);
				}
			}

			if (global_constrain_focal == 1) {
				printf("  Round[%d]: df = %0.3f\n",
					global_round, global_init_focal - x[6]);
			}

			global_round++;
		}
	}


	/* Refine the pose of a single camera, and optionally its focal length and its
	 * radial distortion, with cminpack. The 3D points do not move.
	 *
	 * num_points   number of 2D-3D pairs
	 * points       the 3D points
	 * projs        the measured image points, in pixels, y up
	 * params       the camera; it is updated in place
	 * adjust_focal when non-zero, the focal length is a free parameter
	 * estimate_distortion when non-zero, k0 and k1 are free parameters
	 *
	 * The solver starts from the current values. The constraints of the camera
	 * (params->constrained, params->constraints, params->weights) are turned into
	 * extra residuals of the least-squares problem. */
	void camera_refine(int num_points, easy3d::dvec3 *points, easy3d::dvec2 *projs,
		camera_params_t *params, int adjust_focal,
		int estimate_distortion)
	{
		if (adjust_focal) {
			/* 7 parameters, or 9 when the distortion is estimated:
			 * [ t0 t1 t2 | w0 w1 w2 | f | k0 k1 ]. The rotation correction w starts
			 * at zero, because the current rotation is the starting point. */
			int num_camera_params = 7;
			double x[9] = { params->t[0], params->t[1], params->t[2],
				0.0, 0.0, 0.0, params->f, params->k[0], params->k[1] };
			double Rnew[9];

			sfm_global_t globs;
			int focal_constraint = 0;

			if (estimate_distortion)
				num_camera_params += 2;

			globs.num_cameras = 1;
			globs.num_points = num_points;
			globs.est_focal_length = 1;
			globs.const_focal_length = 0;
			globs.explicit_camera_centers = 1;
			globs.global_params.f = params->f;
			globs.init_params = params;
			globs.estimate_distortion = estimate_distortion;

			global_num_points = num_points;
			global_params = &globs;
			global_points = points;
			global_projections = projs;
			global_round = 0;

			/* Turn the focal constraint of the camera into a residual. The weight
			 * is multiplied by the number of points, so it stays comparable to the
			 * sum of the point residuals. */
			if (params->constrained[6]) {
				printf("[camera_refine] Constraining focal length to %0.3f "
					"(weight: %0.3f)\n",
					params->constraints[6],
					num_points * params->weights[6]);
				focal_constraint = 1;
				global_init_focal = params->constraints[6];
				global_constrain_focal = 1;
				global_constrain_focal_weight =
					1.0e0 /*1.0e1*/ * num_points * params->weights[6];
			}
			else {
				focal_constraint = 0;
				global_init_focal = 0.0;
				global_constrain_focal = 0;
				global_constrain_focal_weight = 0.0;
			}

			if (estimate_distortion) {
				/* Weak pull of k0 and k1 towards zero, so they cannot run away
				 * when the images do not need much distortion. */
				global_constrain_rd_weight = 0.05 * num_points;
				// 1.0e-1 * num_points;
			}

			/* Number of residuals: two per point, plus the focal constraint, plus
			 * two distortion constraints. lmdif stops when the relative change of
			 * the cost falls below 1.0e-12. */
			lmdif_driver2((void*)camera_refine_residual,
				2 * num_points + focal_constraint +
				2 * estimate_distortion,
				num_camera_params, x, 1.0e-12);

			/* Copy the result back: the translation is absolute, the rotation is
			 * the old one with the correction applied, the focal length is the new
			 * value. */
			/* Copy out the parameters */
			memcpy(params->t, x + 0, 3 * sizeof(double));
			rot_update(params->R, x + 3, Rnew);
			memcpy(params->R, Rnew, 9 * sizeof(double));
			params->f = x[6];

			if (estimate_distortion) {
				params->k[0] = x[7];
				params->k[1] = x[8];
			}
		}
		else {
			/* Fixed focal length: only the pose moves. The parameter vector is
			 * [ t0 t1 t2 | w0 w1 w2 ]. */
			double x[6] = { params->t[0], params->t[1], params->t[2],
				0.0, 0.0, 0.0 };
			double Rnew[9];

			sfm_global_t globs;

			globs.num_cameras = 1;
			globs.num_points = num_points;
			globs.est_focal_length = 0;
			globs.const_focal_length = 1;
			globs.explicit_camera_centers = 1;
			globs.global_params.f = params->f;
			globs.init_params = params;
			globs.estimate_distortion = estimate_distortion;

			global_num_points = num_points;
			global_params = &globs;
			global_points = points;
			global_projections = projs;
			global_round = 0;

			global_init_focal = 0.0;
			global_constrain_focal = 0;
			global_constrain_focal_weight = 0.0;

			lmdif_driver2((void*)camera_refine_residual, 2 * num_points, 6, x, 1.0e-12);

			/* Copy out the parameters */
			memcpy(params->t, x + 0, 3 * sizeof(double));
			rot_update(params->R, x + 3, Rnew);
			memcpy(params->R, Rnew, 9 * sizeof(double));
		}
	}


	/* Project one 3D point with the final camera of the refinement.
	 *
	 * params  the camera (R, t, f, k, or the known intrinsics)
	 * pt      the 3D point, in the world frame
	 * explicit_camera_centers  when set, t is the camera center
	 * undistort  when set, the radial distortion k is applied to the projection
	 *
	 * Returns the image point in pixels, with y up. */
	easy3d::dvec2 sfm_project_final(camera_params_t *params, easy3d::dvec3 pt,
		int explicit_camera_centers, int undistort) {
		double b_cam[3], b_proj[3];
		double b[3] = { pt.x, pt.y, pt.z };
		easy3d::dvec2 proj;

		/* Project! */
		if (!explicit_camera_centers) {
			matrix_product331(params->R, b, b_cam);
			b_cam[0] += params->t[0];
			b_cam[1] += params->t[1];
			b_cam[2] += params->t[2];
		}
		else {
			double b2[3];
			b2[0] = b[0] - params->t[0];
			b2[1] = b[1] - params->t[1];
			b2[2] = b[2] - params->t[2];
			matrix_product331(params->R, b2, b_cam);
		}

		if (!params->known_intrinsics) {
			b_proj[0] = b_cam[0] * params->f;
			b_proj[1] = b_cam[1] * params->f;
			b_proj[2] = b_cam[2];

			b_proj[0] /= -b_proj[2];
			b_proj[1] /= -b_proj[2];

							if (undistort) {
					/* Same forward polynomial as the solver: the radius is measured
					 * in units of 1 / f, so the coefficients do not depend on the
					 * image size. */
					double rsq =
						(b_proj[0] * b_proj[0] + b_proj[1] * b_proj[1]) /
						(params->f * params->f);
				double factor = 1.0 + params->k[0] * rsq + params->k[1] * rsq * rsq;

				b_proj[0] *= factor;
				b_proj[1] *= factor;
			}
		}
		else {
			/* Apply intrinsics */
			double x_n = -b_cam[0] / b_cam[2];
			double y_n = -b_cam[1] / b_cam[2];

			double *k = params->k_known;
			double rsq = x_n * x_n + y_n * y_n;
			double factor = 1.0 + k[0] * rsq +
				k[1] * rsq * rsq + k[4] * rsq * rsq * rsq;

			double dx_x = 2 * k[2] * x_n * y_n + k[3] * (rsq + 2 * x_n * x_n);
			double dx_y = k[2] * (rsq + 2 * y_n * y_n) + 2 * k[3] * x_n * y_n;

			double x_d = x_n * factor + dx_x;
			double y_d = y_n * factor + dx_y;

			double *K = params->K_known;
			b_proj[0] = K[0] * x_d + K[1] * y_d + K[2];
			b_proj[1] = K[4] * y_d + K[5];
		}

		proj = easy3d::dvec2(b_proj[0], b_proj[1]);
		return proj;
	}



	/* Compute an updated rotation matrix given the initial rotation (R)
	* and the correction (w).
	*
	* w is a rotation vector: its direction is the axis and its length is the
	* angle in radians. The function applies Rodrigues' formula,
	* Rnew = R * (I + sin(t) * N + (1 - cos(t)) * N * N), where N is the skew
	* matrix of the unit axis. The correction is applied on the left, so it is a
	* rotation in the camera frame. A zero w copies R. */
	void rot_update(double *R, double *w, double *Rnew)
	{
		double theta, sinth, costh, n[3];
		double nx[9], nxsq[9];
		double term2[9], term3[9];
		double tmp[9], dR[9];

		double ident[9] =
		{ 1.0, 0.0, 0.0,
		0.0, 1.0, 0.0,
		0.0, 0.0, 1.0 };

		theta = sqrt(w[0] * w[0] + w[1] * w[1] + w[2] * w[2]);

		if (theta == 0.0) {
			memcpy(Rnew, R, sizeof(double) * 9);
			return;
		}

		n[0] = w[0] / theta;
		n[1] = w[1] / theta;
		n[2] = w[2] / theta;

		nx[0] = 0.0;   nx[1] = -n[2];  nx[2] = n[1];
		nx[3] = n[2];  nx[4] = 0.0;    nx[5] = -n[0];
		nx[6] = -n[1]; nx[7] = n[0];   nx[8] = 0.0;

		matrix_product33(nx, nx, nxsq);

		sinth = sin(theta);
		costh = cos(theta);

		matrix_scale(3, 3, nx, sinth, term2);
		matrix_scale(3, 3, nxsq, 1.0 - costh, term3);

		matrix_sum(3, 3, 3, 3, ident, term2, tmp);
		matrix_sum(3, 3, 3, 3, tmp, term3, dR);

		matrix_product33(dR, R, Rnew);
	}


	/* Project one point with a rotated camera and a pinhole model.
	 *
	 * init   the camera that holds R and t
	 * K      3x3 intrinsics (only K[0] is used)
	 * w      rotation correction, applied to init->R
	 * dt     camera center (or translation)
	 * b      the 3D point
	 * p      the output image point
	 * explicit_camera_centers  when set, dt is the camera center */
	void sfm_project(camera_params_t *init, double *K,
		double *w, double *dt, double *b, double *p,
		int explicit_camera_centers)
	{
		double *R, *t;

		double Rnew[9];
		double tnew[3];

		double b_cam[3], b_proj[3];

		R = init->R;
		t = init->t;

		rot_update(R, w, Rnew);

		tnew[0] = dt[0]; // t[0] + dt[0];
		tnew[1] = dt[1]; // t[1] + dt[1];  // 0.0
		tnew[2] = dt[2]; // t[2] + dt[2];  // 0.0

		/* Project! */
		if (!explicit_camera_centers) {
			matrix_product331(Rnew, b, b_cam);
			b_cam[0] += tnew[0];
			b_cam[1] += tnew[1];
			b_cam[2] += tnew[2];
		}
		else {
			double b2[3];
			b2[0] = b[0] - tnew[0];
			b2[1] = b[1] - tnew[1];
			b2[2] = b[2] - tnew[2];
			matrix_product331(Rnew, b2, b_cam);
		}

		if (!init->known_intrinsics) {
			matrix_product331(K, b_cam, b_proj);
			p[0] = -b_proj[0] / b_proj[2];
			p[1] = -b_proj[1] / b_proj[2];
		}
		else {
			/* Apply intrinsics */
			double x_n = -b_cam[0] / b_cam[2];
			double y_n = -b_cam[1] / b_cam[2];

			double *k = init->k_known;
			double rsq = x_n * x_n + y_n * y_n;
			double factor = 1.0 + k[0] * rsq +
				k[1] * rsq * rsq + k[4] * rsq * rsq * rsq;

			double dx_x = 2 * k[2] * x_n * y_n + k[3] * (rsq + 2 * x_n * x_n);
			double dx_y = k[2] * (rsq + 2 * y_n * y_n) + 2 * k[3] * x_n * y_n;

			double x_d = x_n * factor + dx_x;
			double y_d = y_n * factor + dx_y;

			double *K = init->K_known;
			p[0] = K[0] * x_d + K[1] * y_d + K[2];
			p[1] = K[4] * y_d + K[5];
		}
	}



	/* Project one point with a pinhole model and radial distortion.
	 *
	 * init   the camera (only t and the known intrinsics are used)
	 * K      3x3 intrinsics
	 * k      the two distortion coefficients (or a pointer offset into the
	 *        parameter vector)
	 * R      the rotation to use, already updated
	 * dt     camera center (or translation)
	 * b      the 3D point
	 * p      the output image point
	 * undistort  when non-zero, apply the forward polynomial
	 *            p = p * (1 + k0 * r^2 + k1 * r^4), r in units of 1 / f
	 * explicit_camera_centers  when set, dt is the camera center */
	void sfm_project_rd(camera_params_t *init, double *K, double *k,
		double *R, double *dt, double *b, double *p,
		int undistort, int explicit_camera_centers)
	{
		double *t;

		double tnew[3];
		double b_cam[3];

		t = init->t;

		tnew[0] = dt[0];
		tnew[1] = dt[1];
		tnew[2] = dt[2];

		/* Project! */
		if (!explicit_camera_centers) {
			matrix_product331(R, b, b_cam);
			b_cam[0] += tnew[0];
			b_cam[1] += tnew[1];
			b_cam[2] += tnew[2];
		}
		else {
			double b2[3];
			b2[0] = b[0] - tnew[0];
			b2[1] = b[1] - tnew[1];
			b2[2] = b[2] - tnew[2];
			matrix_product331(R, b2, b_cam);
		}

		if (!init->known_intrinsics) {
			p[0] = -b_cam[0] * K[0] / b_cam[2];
			p[1] = -b_cam[1] * K[0] / b_cam[2];
		}
		else {
			/* Apply intrinsics */
			double x_n = -b_cam[0] / b_cam[2];
			double y_n = -b_cam[1] / b_cam[2];

			double *k = init->k_known;
			double rsq = x_n * x_n + y_n * y_n;
			double factor = 1.0 + k[0] * rsq +
				k[1] * rsq * rsq + k[4] * rsq * rsq * rsq;

			double dx_x = 2 * k[2] * x_n * y_n + k[3] * (rsq + 2 * x_n * x_n);
			double dx_y = k[2] * (rsq + 2 * y_n * y_n) + 2 * k[3] * x_n * y_n;

			double x_d = x_n * factor + dx_x;
			double y_d = y_n * factor + dx_y;

			double *K = init->K_known;
			p[0] = K[0] * x_d + K[1] * y_d + K[2];
			p[1] = K[4] * y_d + K[5];
		}

		// p[0] = b_cam[0] * K[0] / b_cam[2];
		// p[1] = b_cam[1] * K[0] / b_cam[2];

		/* Apply radial distortion */
		if (undistort) {
#ifndef TEST_FOCAL
			double k1 = k[0], k2 = k[1];
#else
			double k1 = k[0] / init->k_scale;
			double k2 = k[1] / init->k_scale;
#endif

			double rsq = (p[0] * p[0] + p[1] * p[1]) / (K[0] * K[0]);
			double factor = 1.0 + k1 * rsq + k2 * rsq * rsq;

			p[0] *= factor;
			p[1] *= factor;
		}
	}





	/* Allocate memory and stop the program when the allocation fails. The
	 * 'where' text goes into the error message, so the caller can be found. */
	static void *safe_malloc(int n, const char *where)
	{
		void *mem = malloc(n);

		if (mem == NULL) {
			if (where) {
				printf("[safe_malloc] Error allocating %d bytes "
					"of memory at %s\n", n, where);
			}
			else {
				printf("[safe_malloc] Error allocating %d bytes of memory\n", n);
			}

			fflush(stdout);
			exit(1);
		}

		return mem;
	}

	/* Cache of the rotations of the last call. SBA asks for the projection of
	 * many points of the same camera with the same parameters, and rotating the
	 * camera again for every point is expensive. The cache keeps the rotation
	 * vector and the rotation matrix of each camera, and is rebuilt only when the
	 * rotation vector changes. */
	static double *global_last_ws = NULL;
	static double *global_last_Rs = NULL;

	/* Reprojection routine that SBA calls during the iteration. This is the
	 * fastest path: it uses the rotation cache and applies the distortion only
	 * when the bundle estimates it.
	 *
	 * j     camera index
	 * i     point index
	 * aj    the camera parameters, cnp values
	 * bi    the 3D point
	 * xij   the output image point */
	static void sfm_project_point3(int j, int i, double *aj, double *bi,
		double *xij, void *adata)
	{
		sfm_global_t *globs = (sfm_global_t *)adata;

		double K[9] =
		{ 1.0, 0.0, 0.0,
		0.0, 1.0, 0.0,
		0.0, 0.0, 1.0 };

		double *w, *dt, *k;

		/* Compute intrinsics */
		if (!globs->est_focal_length) {
			K[0] = K[4] = globs->init_params[j].f; // globs->global_params.f;
		}
		else if (globs->const_focal_length) {
			printf("Error: case of constant focal length "
				"has not been implemented.\n");
			K[0] = K[4] = globs->global_params.f;
		}
		else {
#ifndef TEST_FOCAL
			K[0] = K[4] = aj[6];
#else
			K[0] = K[4] = aj[6] / globs->init_params[j].f_scale;
#endif
		}

		/* Compute translation, rotation update */
		dt = aj + 0;
		w = aj + 3;

		if (globs->est_focal_length)
			k = aj + 7;
		else
			k = aj + 6;

		if (w[0] != global_last_ws[3 * j + 0] ||
			w[1] != global_last_ws[3 * j + 1] ||
			w[2] != global_last_ws[3 * j + 2]) {

			rot_update(globs->init_params[j].R, w, global_last_Rs + 9 * j);
			global_last_ws[3 * j + 0] = w[0];
			global_last_ws[3 * j + 1] = w[1];
			global_last_ws[3 * j + 2] = w[2];
		}

		sfm_project_rd(globs->init_params + j, K, k, global_last_Rs + 9 * j,
			dt, bi, xij, globs->estimate_distortion,
			globs->explicit_camera_centers);
	}

	/* Same as sfm_project_point3(), but the 3D point comes from the point array
	 * of the context. SBA uses this form when the points do not move. */
	static void sfm_project_point3_mot(int j, int i, double *aj,
		double *xij, void *adata)
	{
		sfm_global_t *globs = (sfm_global_t *)adata;
		double *b = globs->points[i].data();

		sfm_project_point3(j, i, aj, b, xij, adata);
	}


/* The sba library version 1.2.1 changed the signature of the levmar calls:
 * the 2 element 'jac_pattern' argument was removed and the options array grew.
 * The code below keeps both forms. */
#define SBA_V121

	/* Run the sparse bundle adjustment on all cameras and all points.
	 *
	 * num_pts            number of 3D points
	 * num_cameras        number of cameras
	 * ncons              number of camera constraints per camera
	 * vmask              visibility mask, one byte per (point, camera) pair
	 * projections        measured image points, two doubles per visible pair
	 * est_focal_length   when non-zero, each camera gets its own focal length
	 * const_focal_length when non-zero, all cameras share one focal length
	 *                    (not implemented)
	 * undistort          when non-zero, each camera also gets k0 and k1
	 * explicit_camera_centers  when non-zero, t is the camera center
	 * init_camera_params cameras in and out
	 * init_pts           3D points in and out
	 * use_constraints    when non-zero, apply the camera constraints
	 * use_point_constraints when non-zero, apply the point constraints
	 * pt_constraints     constraint position of every point (0,0,0 means none)
	 * pt_constraint_weight weight of the point constraints
	 * fix_points         when non-zero, only the cameras move
	 * eps2               relative stopping threshold of the solver
	 * Vout..Wout         output of the SVD, used to reject ill-conditioned points
	 *
	 * The camera parameter vector of one camera has this layout:
	 *   [ t0 t1 t2 | w0 w1 w2 | f | k0 k1 ]
	 * t and w are the translation and the rotation correction. f is present when
	 * the focal length is estimated, k0 and k1 when the distortion is estimated.
	 * After the cameras come three values per point. */
	void bundle_adjustment(int num_pts, int num_cameras, int ncons,
		char *vmask,
		double *projections,
		int est_focal_length,
		int const_focal_length,
		int undistort,
		int explicit_camera_centers,
		camera_params_t *init_camera_params,
		easy3d::dvec3 *init_pts,
		int use_constraints,
		int use_point_constraints,
		easy3d::dvec3 *pt_constraints,
		double pt_constraint_weight,
		int fix_points,
		double eps2,
		double *Vout,
		double *Sout,
		double *Uout, double *Wout
		/* size num_cameras ** 2 * cnp * cnp */)
	{
		int cnp;
		double *params;

#ifdef SBA_V121
		double opts[6]; // opts[5];
#else
		double opts[3];
#endif
		double info[10];

		int i, j, base;
		int num_camera_params, num_pt_params, num_params;

		sfm_global_t global_params;

		// #ifndef SBA_V121
		camera_constraints_t *constraints = NULL;
		// #endif

		point_constraints_t *point_constraints = NULL;

		/* The focal length enters the solver in thousands of pixels and the
		 * distortion is multiplied by 5, so both are of order one. The original
		 * values are restored at the end. */
		const double f_scale = 0.001;
		const double k_scale = 5.0;

		/* Number of parameters of one camera: pose, then focal length, then
		 * distortion. */
		if (est_focal_length)
			cnp = 7;
		else
			cnp = 6;

		if (undistort)
			cnp += 2;

		num_camera_params = cnp * num_cameras;
		num_pt_params = 3 * num_pts;
		num_params = num_camera_params + num_pt_params;

		params = (double *)safe_malloc(sizeof(double) * num_params, "params");

		/* Fill parameters */
		for (j = 0; j < num_cameras; j++) {
			int c = 0;

#ifdef TEST_FOCAL
			init_camera_params[j].f_scale = f_scale;
			init_camera_params[j].k_scale = k_scale;
#else
			init_camera_params[j].f_scale = 1.0;
			init_camera_params[j].k_scale = 1.0;
#endif

			/* Translation is zero */
			params[cnp * j + 0] = init_camera_params[j].t[0]; // 0.0;
			params[cnp * j + 1] = init_camera_params[j].t[1]; // 0.0;
			params[cnp * j + 2] = init_camera_params[j].t[2]; // 0.0;

			/* Rotation is zero */
			params[cnp * j + 3] = 0.0;
			params[cnp * j + 4] = 0.0;
			params[cnp * j + 5] = 0.0;

			if (est_focal_length) {
				/* Focal length is initial estimate */
#ifndef TEST_FOCAL
				params[cnp * j + 6] = init_camera_params[j].f;
#else
				params[cnp * j + 6] =
					init_camera_params[j].f * init_camera_params[j].f_scale;
#endif
				c = 7;
			}
			else {
				c = 6;
			}

			if (undistort) {
#ifndef TEST_FOCAL
				params[cnp * j + c] = init_camera_params[j].k[0];
				params[cnp * j + c + 1] = init_camera_params[j].k[1];
#else
				double scale = init_camera_params[j].k_scale;
				params[cnp * j + c] = init_camera_params[j].k[0] * scale;
				params[cnp * j + c + 1] = init_camera_params[j].k[1] * scale;
#endif
			}
		}

		base = num_camera_params;
		for (i = 0; i < num_pts; i++) {
			params[base + 3 * i + 0] = init_pts[i].x;
			params[base + 3 * i + 1] = init_pts[i].y;
			params[base + 3 * i + 2] = init_pts[i].z;
		}

		/* Options of the SBA solver: initial damping, minimum and maximum damping
		 * and the stopping tests. opts[2] holds the relative error threshold that
		 * the caller passes in. */
		opts[0] = 1.0e-3;
		opts[1] = 1.0e-10; // 1.0e-15;
		opts[2] = eps2; // 0.0;  // 1.0e-10; // 1.0e-15;

#ifdef SBA_V121
		opts[3] = 1.0e-12;
		// opts[4] = 4.0e-2;
		opts[4] = 0.0;
		opts[5] = 4.0e-2; // change this back to opts[4] for sba v1.2.1
#endif

		// opts[1] = 1.0e-8;
		// opts[2] = 1.0e-8;

		// #ifndef SBA_V121
		/* Copy the camera constraints into the arrays that SBA expects. A
		 * constraint is a target value plus a weight. When the focal length or the
		 * distortion are scaled above, the target and the weight must be scaled in
		 * the same way: the weight of a scaled value x' = s * x grows with
		 * 1 / s^2, because the residual is weight * (x' - target'). */
		if (use_constraints) {
			constraints =
				(camera_constraints_t *)
				malloc(num_cameras * sizeof(camera_constraints_t));

			for (i = 0; i < num_cameras; i++) {
				constraints[i].constrained = (char *)malloc(cnp);
				constraints[i].constraints =
					(double *)malloc(sizeof(double) * cnp);
				constraints[i].weights = (double *)malloc(sizeof(double) * cnp);

				memcpy(constraints[i].constrained,
					init_camera_params[i].constrained, cnp * sizeof(char));
				memcpy(constraints[i].constraints,
					init_camera_params[i].constraints, cnp * sizeof(double));
				memcpy(constraints[i].weights,
					init_camera_params[i].weights, cnp * sizeof(double));

#ifdef TEST_FOCAL
				if (est_focal_length) {
					constraints[i].constraints[6] *= f_scale;
					constraints[i].weights[6] *= (1.0 / (f_scale * f_scale));
				}

				if (undistort) {
					constraints[i].constraints[7] *= k_scale;
					constraints[i].weights[7] *= (1.0 / (k_scale * k_scale));

					constraints[i].constraints[8] *= k_scale;
					constraints[i].weights[8] *= (1.0 / (k_scale * k_scale));
				}
#endif
			}
		}
		// #endif

		/* Point constraints pull a 3D point to a fixed position. A constraint
		 * of (0, 0, 0) means that the point is free. */
		if (use_point_constraints) {
			point_constraints =
				(point_constraints_t *)
				malloc(num_pts * sizeof(point_constraints_t));

			for (i = 0; i < num_pts; i++) {
				if (pt_constraints[i].x == 0.0 && pt_constraints[i].y == 0.0 && pt_constraints[i].z == 0.0) {
					point_constraints[i].constrained = 0;
					point_constraints[i].constraints[0] = 0.0;
					point_constraints[i].constraints[1] = 0.0;
					point_constraints[i].constraints[2] = 0.0;
					point_constraints[i].weight = 0.0;
				}
				else {
					// printf("[run_sfm] Constraining point %d\n", i);
					point_constraints[i].constrained = 1;
					point_constraints[i].weight = pt_constraint_weight;
					point_constraints[i].constraints[0] = pt_constraints[i].x;
					point_constraints[i].constraints[1] = pt_constraints[i].y;
					point_constraints[i].constraints[2] = pt_constraints[i].z;
				}
			}
		}

		/* Fill the context that the projection routine reads. The camera array is
		 * the one of the caller, so the projection routine always sees the initial
		 * rotations and the translations. */
		/* Fill global param struct */
		global_params.num_cameras = num_cameras;
		global_params.num_points = num_pts;
		global_params.num_params_per_camera = cnp;

		global_params.est_focal_length = est_focal_length;
		global_params.const_focal_length = const_focal_length;
		global_params.estimate_distortion = undistort;
		global_params.explicit_camera_centers = explicit_camera_centers,

			global_params.global_params.f = 1.0;
		global_params.init_params = init_camera_params;

		global_last_ws =
			(double*)safe_malloc(3 * num_cameras * sizeof(double), "global_last_ws");

		global_last_Rs =
			(double*)safe_malloc(9 * num_cameras * sizeof(double), "global_last_ws");

		global_params.points = init_pts;

		for (i = 0; i < num_cameras; i++) {
			global_last_ws[3 * i + 0] = 0.0;
			global_last_ws[3 * i + 1] = 0.0;
			global_last_ws[3 * i + 2] = 0.0;

			memcpy(global_last_Rs + 9 * i,
				init_camera_params[i].R, 9 * sizeof(double));
		}

		/* Run the sparse bundle adjustment. SBA solves the normal equations with
		 * the Schur complement: it factorises the camera block first and then
		 * eliminates the points, which is what makes a large number of points
		 * affordable. When fix_points is set, only the cameras move. */
#define MAX_ITERS 150 // 256
#define VERBOSITY 1

#ifdef SBA_V121
		if (fix_points == 0) {
				sba_motstr_levmar(num_pts, num_cameras, ncons,
					vmask, params, cnp, 3, projections, NULL, 2,
					//remove NULL in prev line for sba v1.2.1
					sfm_project_point3, NULL,
					(void *)(&global_params),
					MAX_ITERS, VERBOSITY, opts, info,
					use_constraints, constraints,
					use_point_constraints,
					point_constraints, Vout, Sout, Uout, Wout);
		}
		else {
				sba_mot_levmar(num_pts, num_cameras, ncons,
					vmask, params, cnp, projections, NULL, 2,
					sfm_project_point3_mot, NULL,
					(void *)(&global_params),
					MAX_ITERS, VERBOSITY, opts, info,
					use_constraints, constraints);
		}
#else
		if (fix_points == 0) {
			sba_motstr_levmar(num_pts, num_cameras, ncons,
				vmask, params, cnp, 3, projections, 2,
				sfm_project_point2, NULL, (void *)(&global_params),
				MAX_ITERS, VERBOSITY, opts, info,
				use_constraints, constraints,
				Vout, Sout, Uout, Wout);
		}
		else {
			sba_mot_levmar(num_pts, num_cameras, ncons,
				vmask, params, cnp, projections, 2,
				sfm_mot_project_point, NULL, (void *)(&global_params),
				MAX_ITERS, VERBOSITY, opts, info);
		}
#endif

		printf("[run_sfm] Number of iterations: %d\n", (int)info[5]);
		printf("info[6] = %0.3f\n", info[6]);

		/* Copy the result back into the cameras. The parameter vector holds the
		 * absolute translation and center, not an increment. The rotation is the
		 * old rotation with the correction w applied on the left. The focal length
		 * and the distortion are divided by their scale. */
		/* Copy out the params */
		for (j = 0; j < num_cameras; j++) {
			double *dt = params + cnp * j + 0;
			double *w = params + cnp * j + 3;
			double Rnew[9];
			int c;

			/* Translation */
			init_camera_params[j].t[0] = dt[0];
			init_camera_params[j].t[1] = dt[1];
			init_camera_params[j].t[2] = dt[2];
			// init_camera_params[j].t[0] += dt[0];
			// init_camera_params[j].t[1] += dt[1];
			// init_camera_params[j].t[2] += dt[2];

			/* Rotation */
			rot_update(init_camera_params[j].R, w, Rnew);
			memcpy(init_camera_params[j].R, Rnew, 9 * sizeof(double));

			/* Focal length */
			if (est_focal_length) {
				c = 7;
#ifndef TEST_FOCAL
				init_camera_params[j].f = params[cnp * j + 6];
#else
				init_camera_params[j].f =
					params[cnp * j + 6] / init_camera_params[j].f_scale;
#endif
			}
			else {
				c = 6;
			}

			if (undistort) {
#ifndef TEST_FOCAL
				init_camera_params[j].k[0] = params[cnp * j + c];
				init_camera_params[j].k[1] = params[cnp * j + c + 1];
#else
				double scale = init_camera_params[j].k_scale;
				init_camera_params[j].k[0] = params[cnp * j + c] / scale;
				init_camera_params[j].k[1] = params[cnp * j + c + 1] / scale;
#endif
			}

#ifdef TEST_FOCAL
			init_camera_params[j].f_scale = 1.0;
			init_camera_params[j].k_scale = 1.0;
#endif
		}

		base = num_camera_params;
		for (i = 0; i < num_pts; i++) {
			init_pts[i].x = params[base + 3 * i + 0];
			init_pts[i].y = params[base + 3 * i + 1];
			init_pts[i].z = params[base + 3 * i + 2];
		}

		// #define DEBUG_SFM
#ifdef DEBUG_SFM
		for (i = 0; i < num_cameras; i++) {
			int num_projs = 0;
			double error = 0.0;
			double error_max = 0.0;
			int idx_max = 0;
			double px_max = 0.0, py_max = 0.0;

			double K[9] = { init_camera_params[i].f, 0.0, 0.0,
				0.0, init_camera_params[i].f, 0.0,
				0.0, 0.0, 1.0 };
			double w[3] = { 0.0, 0.0, 0.0 };
			double dt[3] = { init_camera_params[i].t[0],
				init_camera_params[i].t[1],
				init_camera_params[i].t[2] };

			// double dt[3] = { 0.0, 0.0, 0.0 };

			for (j = 0; j < num_pts; j++) {
				double b[3], pr[2];
				double dx, dy, dist;

				if (!vmask[j * num_cameras + i])
					continue;

				b[0] = Vx(init_pts[j]);
				b[1] = Vy(init_pts[j]);
				b[2] = Vz(init_pts[j]);

				sfm_project(&(init_camera_params[i]), K, w, dt, b, pr,
					global_params.explicit_camera_centers);

				dx = pr[0] - Vx(projections[j * num_cameras + i]);
				dy = pr[1] - Vy(projections[j * num_cameras + i]);

				dist = dx * dx + dy * dy;
				error += dist;

				if (dist > error_max) {
					idx_max = j;
					error_max = dist;
					px_max = Vx(projections[j * num_cameras + i]);
					py_max = Vy(projections[j * num_cameras + i]);
				}

				num_projs++;
			}

			printf("Camera %d:  error = %0.3f (%0.3f)\n", i,
				error, sqrt(error / num_projs));
			printf("           error_max = %0.3f (%d)\n", sqrt(error_max), idx_max);
			printf("           proj = %0.3f, %0.3f\n", px_max, py_max);
		}
#endif /* DEBUG_SFM */

		/* Free the temporary arrays. SBA copies what it needs, so nothing of it
		 * stays alive after the call. */
		free(params);

		// #ifndef SBA_V121
		if (use_constraints) {
			for (i = 0; i < num_cameras; i++) {
				free(constraints[i].constraints);
				free(constraints[i].constrained);
				free(constraints[i].weights);
			}
			free(constraints);
		}

		free(global_last_ws);
		free(global_last_Rs);

		// #endif
	}


}













/* -----------------------------------------------------------------------------
 * Part 2: camera refinement, camera initialisation and two-view geometry.
 * -------------------------------------------------------------------------- */

#include "../../3rd_party/mvglib/qsort.h"
#include "../../3rd_party/mvglib/triangulate.h"
namespace sfm {

	/* Put a camera into the neutral state: identity rotation, no movement, zero
	 * focal length, no distortion and no constraints. When the image carries known
	 * intrinsics, they are copied into K_known and k_known.
	 *
	 * data    the image of the camera
	 * camera  the camera to fill */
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



	/* Compare two doubles for qsort(). */
	static int compare_doubles(const void *d1, const void *d2)
	{
		double a = *(double *)d1;
		double b = *(double *)d2;

		if (a < b) return -1;
		if (a > b) return 1;
		return 0;
	}

	/* Refine one camera on its 2D-3D pairs and drop the pairs that do not fit.
	 *
	 * The camera is first refined with the focal length and the distortion fixed.
	 * Then the refinement runs again with the requested freedom, and the points
	 * whose reprojection error is above a threshold are removed. The loop repeats
	 * until no point is removed.
	 *
	 * data      the image of the camera (its constraints are used)
	 * num_points number of 2D-3D pairs
	 * points    the 3D points
	 * projs     the measured image points, in pixels, y up
	 * pt_idxs   index of every point, only used in the log messages
	 * camera    the camera, updated in place
	 * error_out when not NULL, receives the mean reprojection error
	 * adjust_focal, estimate_distortion  freedom of the refinement
	 * remove_outliers when false, the loop stops after one refinement
	 * min_proj_error_threshold, max_proj_error_threshold  bounds of the outlier
	 *      threshold, in pixels
	 *
	 * Returns the indices of the points that stay in the camera. */
	std::vector<int> refine_camera_parameters(const ImageData &data,
		int num_points,
		easy3d::dvec3 *points, easy3d::dvec2 *projs,
		int *pt_idxs, camera_params_t *camera,
		double *error_out,
		bool adjust_focal,
		bool remove_outliers,
		//                                         bool optimize_for_fisheye,
		bool estimate_distortion,
		double min_proj_error_threshold,
		double max_proj_error_threshold)
	{
		int num_points_curr = num_points;
		easy3d::dvec3 *points_curr = new easy3d::dvec3[num_points]();
		easy3d::dvec2 *projs_curr = new easy3d::dvec2[num_points]();

		memcpy(points_curr, points, num_points * sizeof(easy3d::dvec3));
		memcpy(projs_curr, projs, num_points * sizeof(easy3d::dvec2));

		std::vector<int> inliers;

		for (int i = 0; i < num_points; i++)
			inliers.push_back(i);

		int round = 0;

		/* First refine with the focal length fixed and no distortion. The pose is
		 * usually close to the truth already, so this only cleans the detection
		 * noise before the focal length is allowed to move. */
		camera_refine(num_points_curr, points_curr, projs_curr, camera, 0, 0);

		while (1) {
			printf("[RefineCameraParameters] Calling with %d points\n",
				num_points_curr);

			camera_refine(num_points_curr, points_curr, projs_curr, camera,
				adjust_focal ? 1 : 0, estimate_distortion ? 1 : 0);

			if (!remove_outliers)
				break;

			easy3d::dvec3 *points_next = new easy3d::dvec3[num_points]();
			easy3d::dvec2 *projs_next = new easy3d::dvec2[num_points]();

			int count = 0;
			double error = 0.0;
			std::vector<int> inliers_next;

			double *errors = new double[num_points_curr]();

			for (int i = 0; i < num_points_curr; i++) {
				easy3d::dvec2 pr = sfm_project_final(camera, points_curr[i], 1,
					estimate_distortion ? 1 : 0);

				double dx = pr.x - projs_curr[i].x;
				double dy = pr.y - projs_curr[i].y;
				double diff = sqrt(dx * dx + dy * dy);

				errors[i] = diff;
				error += diff;
			}

			printf("[RefineCameraParameters] Error: %0.3f\n",
				error / num_points_curr);

			/* Sort and histogram errors. The 95th percentile is a robust estimate of
			 * the error of the good points, which is not pulled up by the outliers. */
			double med = kth_element_copy(num_points_curr,
				static_cast<int>(std::lround(0.95 * num_points_curr)),
				errors);

			/* We will tolerate any match with projection error < 8.0. The threshold
			 * follows the data, but it is clamped, so a bad camera cannot accept a
			 * very large error. */
			double threshold = 1.2 * NUM_STDDEV * med; /* k * stddev */
			threshold = std::min(std::max(threshold, min_proj_error_threshold), max_proj_error_threshold);

			printf("[RefineCameraParameters] Threshold = %0.3f\n", threshold);
			for (int i = 0; i < num_points_curr; i++) {
				if (errors[i] < threshold) {
					inliers_next.push_back(inliers[i]);

					points_next[count] = points_curr[i];
					projs_next[count] = projs_curr[i];

					count++;
				}
				else {
					if (pt_idxs != NULL) {
						printf("[RefineCameraParameters] Removing point [%d] with "
							"reprojection error %0.3f\n", pt_idxs[i],
							errors[i]);
					}
					else {
						printf("[RefineCameraParameters] Removing point with "
							"reprojection error %0.3f\n", errors[i]);
					}
				}
			}

#if 1
			qsort(errors, num_points_curr, sizeof(double), compare_doubles);

			double pr_min = errors[0];
			double pr_max = errors[num_points_curr - 1];
			double pr_step = (pr_max - pr_min) / NUM_ERROR_BINS;

			/* Break histogram into 10 bins */
			int idx_count = 0;
			for (int i = 0; i < NUM_ERROR_BINS; i++) {
				double max = pr_min + (i + 1) * pr_step;
				int start = idx_count;

				while (idx_count < num_points_curr && errors[idx_count] <= max)
					idx_count++;

				int bin_size = idx_count - start;
				// 			printf("   E[%0.3e--%0.3e]: %d [%0.3f]\n",
				// 				max - pr_step, max, bin_size,
				// 				bin_size / (double)num_points_curr);
			}
#endif

			delete[] points_curr;
			delete[] projs_curr;
			delete[] errors;

			points_curr = points_next;
			projs_curr = projs_next;

			/* When no point was removed, the camera and the inliers agree, and
			 * the loop can stop. */
			if (count == num_points_curr)
				break;  /* We're done */

			num_points_curr = count;

			inliers = inliers_next;

			if (count == 0) /* Out of measurements */
				break;

			round++;

			if (error_out != NULL) {
				*error_out = error;
			}
		}

		printf("[RefineCameraParameters] Exiting after %d rounds "
			"with %d / %d points\n", round + 1, num_points_curr, num_points);

		delete[] points_curr;
		delete[] projs_curr;

		return inliers;
	}


	/* Force the intrinsics to have a positive focal length, and recompute the pose
	 * from the projection matrix and the corrected intrinsics.
	 *
	 * P      3x4 projection matrix, in and out (its scale may change sign)
	 * K      3x3 intrinsics, in and out
	 * R      3x3 rotation, output
	 * t      3 translation, output
	 *
	 * The decomposition K * [R | t] is not unique: the sign of K can be flipped
	 * together with a flip of R, and the third axis can be negated alone. The
	 * function removes the ambiguity, so that f is positive. */
	void fix_intrinsics(double *P, double *K, double *R, double *t) {
		/* Check the parity along the diagonal */
		int neg = (K[0] < 0.0) + (K[4] < 0.0) + (K[8] < 0.0);

		/* If odd parity, negate the instrinsic matrix */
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
		else {
			/* No change needed */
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



	/* Find the camera of an image from its 2D-3D pairs and check the result.
	 *
	 * A 3x4 projection matrix is first found by RANSAC (find_projection_3x4_ransac)
	 * and split into K, R and t with an RQ decomposition. The pose is then tested
	 * on every pair: the points that reproject well are inliers, the points far
	 * behind the camera are counted, and when almost every point lies behind the
	 * camera, the solution is rejected as mirrored.
	 *
	 * num_points, points_solve, projs_solve  the 2D-3D pairs
	 * idxs_solve    index of every pair, only used in the log messages
	 * K, R, t       the camera, output
	 * proj_estimation_threshold  RANSAC and inlier threshold, in pixels
	 * proj_estimation_threshold_weak  threshold of the weak inliers, in pixels
	 * inliers, inliers_weak, outliers  indices of the pairs, output
	 *
	 * Returns false when no projection matrix is found, when it has too few
	 * inliers, or when the camera points away from the scene. */
	bool find_and_verify_camera(int num_points, easy3d::dvec3 *points_solve, easy3d::dvec2 *projs_solve,
		int *idxs_solve,
		double *K, double *R, double *t,
		double proj_estimation_threshold,
		double proj_estimation_threshold_weak,
		std::vector<int> &inliers,
		std::vector<int> &inliers_weak,
		std::vector<int> &outliers)
	{
		/* First, find the projection matrix */
		double P[12];
		int r = -1;

		if (num_points >= 9) {
			r = find_projection_3x4_ransac(num_points,
				points_solve, projs_solve,
				P, /* 2048 */ 4096 /* 100000 */,
				proj_estimation_threshold);
		}

		if (r == -1) {
			printf("[FindAndVerifyCamera] Couldn't find projection matrix\n");
			return false;
		}

		/* If number of inliers is too low, fail */
		if (r <= MIN_INLIERS_EST_PROJECTION) {
			printf("[FindAndVerifyCamera] Too few inliers to use "
				"projection matrix\n");
			return false;
		}

		/* Split the projection matrix into K and R with an RQ decomposition. The
		 * translaton is the fourth column of P, kept in tinit by fix_intrinsics(). */
		double KRinit[9], Kinit[9], Rinit[9], tinit[3];
		memcpy(KRinit + 0, P + 0, 3 * sizeof(double));
		memcpy(KRinit + 3, P + 4, 3 * sizeof(double));
		memcpy(KRinit + 6, P + 8, 3 * sizeof(double));

		dgerqf_driver(3, 3, KRinit, Kinit, Rinit);

		/* We want our intrinsics to have a certain form */
		fix_intrinsics(P, Kinit, Rinit, tinit);
		matrix_scale(3, 3, Kinit, 1.0 / Kinit[8], Kinit);

		//printf("[FindAndVerifyCamera] Estimated intrinsics:\n");
		//matrix_print(3, 3, Kinit);
		//printf("[FindAndVerifyCamera] Estimated extrinsics:\n");
		//matrix_print(3, 3, Rinit);
		//matrix_print(1, 3, tinit);
		//fflush(stdout);

		/* Check cheirality constraint */
		//printf("[FindAndVerifyCamera] Checking consistency...\n");

		double Rigid[12] =
		{ Rinit[0], Rinit[1], Rinit[2], tinit[0],
		Rinit[3], Rinit[4], Rinit[5], tinit[1],
		Rinit[6], Rinit[7], Rinit[8], tinit[2] };

		/* Test every pair. A point behind the camera makes the projection
		 * meaningless, so those points are counted separately. */
		int num_behind = 0;
		for (int j = 0; j < num_points; j++) {
			double p[4] = {
				points_solve[j].x,
				points_solve[j].y,
				points_solve[j].z, 1.0 };
			double q[3], q2[3];

			matrix_product(3, 4, 4, 1, Rigid, p, q);
			matrix_product331(Kinit, q, q2);

			double pimg[2] = { -q2[0] / q2[2], -q2[1] / q2[2] };
			double diff =
				(pimg[0] - projs_solve[j].x) *
				(pimg[0] - projs_solve[j].x) +
				(pimg[1] - projs_solve[j].y) *
				(pimg[1] - projs_solve[j].y);

			diff = sqrt(diff);

			if (diff < proj_estimation_threshold)
				inliers.push_back(j);

			if (diff < proj_estimation_threshold_weak) {
				inliers_weak.push_back(j);
			}
			else {
				printf("[FindAndVerifyCamera] Removing point [%d] "
					"(reproj. error = %0.3f)\n", idxs_solve[j], diff);
				outliers.push_back(j);
			}

			// EDIT!!!
			if (q[2] > 0.0)
				num_behind++;  /* Cheirality constraint violated */
		}

		if (num_behind >= 0.9 * num_points) {
			printf("[FindAndVerifyCamera] Error: camera is pointing "
				"away from scene\n");
			return false;
		}

		memcpy(K, Kinit, sizeof(double) * 9);
		memcpy(R, Rinit, sizeof(double) * 9);
		memcpy(t, tinit, sizeof(double) * 3);

		// #define COLIN_HACK
#ifdef COLIN_HACK
		matrix_ident(3, R);
		t[0] = t[1] = t[2] = 0.0;
#endif

		return true;
	}


	/* Triangulate two points.
	 *
	 * p, q             the image points in the two cameras, in pixels, y up
	 * c1, c2           the two cameras
	 * proj_error       output, the mean reprojection error in pixels
	 * in_front         output, true when the point is in front of both cameras
	 * angle            output, the angle between the two rays, in degrees
	 * explicit_camera_centers  when set, t is the camera center
	 *
	 * The image points are first converted to normalized coordinates, and the
	 * radial distortion is undone, so the triangulation itself is a plain pinhole
	 * intersection. A small angle means a badly conditioned point. */
	easy3d::dvec3 triangulate(easy3d::dvec2 p, easy3d::dvec2 q,
		camera_params_t c1, camera_params_t c2,
		double &proj_error, bool &in_front, double &angle,
		bool explicit_camera_centers)
	{
		double K1[9], K2[9];
		double K1inv[9], K2inv[9];

		get_intrinsics(c1, K1);
		get_intrinsics(c2, K2);

		matrix_invert(3, K1, K1inv);
		matrix_invert(3, K2, K2inv);

		/* Set up the 3D point */
		// EDIT!!!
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

		/* Triangulate the point */
		easy3d::dvec3 pt;
		if (!explicit_camera_centers) {
			pt = ::triangulate(p_norm, q_norm, c1.R, c1.t, c2.R, c2.t, &proj_error);
		}
		else {
			double t1[3];
			double t2[3];

			/* Put the translation in standard form */
			matrix_product(3, 3, 3, 1, c1.R, c1.t, t1);
			matrix_scale(3, 1, t1, -1.0, t1);
			matrix_product(3, 3, 3, 1, c2.R, c2.t, t2);
			matrix_scale(3, 1, t2, -1.0, t2);

			pt = ::triangulate(p_norm, q_norm, c1.R, t1, c2.R, t2, &proj_error);
		}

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