/*
 * Bundle adjustment and camera geometry helpers.
 *
 * The file has two parts.
 *
 * Part 1 (this block): the Ceres Solver problems. One problem refines all cameras and
 *   all 3D points (bundle_adjustment()), and one small dense problem refines a single
 *   camera with fixed points (camera_refine()). The projection model, its derivatives
 *   (Ceres computes them from the templated code) and the constraints are here too.
 *
 * Part 2 (after the second group of includes): the camera initialisation, the
 *   projection-matrix search for a new camera, and the two-view triangulation of a point.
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

#include <cmath>
#include <cstring>
#include "bundle_adjustment.h"
#include <algorithm>
#include <ceres/ceres.h>
#include "../../3rd_party/mvglib/matrix_driver.h"


/* Scale the focal length and the distortion before the solver sees them. The
 * solver works better when every parameter is close to 1, so the focal length is
 * divided by 1000 (f_scale) and the distortion is multiplied by 5 (k_scale). The
 * scales are undone after the solve. */
#define TEST_FOCAL

/* Number of standard deviations used by the outlier test of a camera. */
#define NUM_STDDEV			2.0 // 3.0 // 6.0

/* Number of bins of the error histogram that is built for the log. */
#define NUM_ERROR_BINS			10

/* A projection matrix is accepted only if RANSAC finds more inliers than this. */
#define MIN_INLIERS_EST_PROJECTION	6 /* 7 */ /* 30 */ /* This constant needs adjustment */

/* The pose of a new camera keeps the principal point of its projection matrix
 * only when that point lies inside the image, that is, within this fraction of
 * the image size from the centre. A point outside the image is impossible for a
 * real lens: the sheared pose then holds the offset instead. */
#define MAX_PRINCIPAL_POINT_SHIFT	0.5



namespace sfm {


	/* The settings of the projection model. Every Ceres cost term holds a copy of
	 * these values, so one problem can mix cameras with and without a free focal
	 * length. */
	struct projection_options_t {
		int est_focal_length;          /* Is the focal length a free parameter? */
		int explicit_camera_centers;   /* Is t the camera center? */
		int estimate_distortion;       /* Are k0 and k1 free parameters? */
		double f_scale;                /* Scale of the focal length in the vector. */
		double k_scale;                /* Scale of the distortion in the vector. */
	};



	/* Rotate R by the small rotation w, with the Rodrigues formula. This is the
	 * templated form of rot_update(), so Ceres can differentiate it.
	 *
	 * w is the rotation vector (axis times angle, in radians). With N the skew
	 * matrix of w and t = |w|, the result is
	 *   Rnew = (I + (sin(t) / t) * N + ((1 - cos(t)) / t^2) * N * N) * R.
	 * Both factors are written with the raw vector w, so they stay finite at
	 * t = 0 and the derivative of the result with respect to w is not zero
	 * there. A zero w copies R. */
	template <typename T>
	static void rot_update_t(const double *R, const T *w, T *Rnew) {
		using std::sqrt;
		using std::sin;
		using std::cos;

		/* The formula below uses sin(theta) / theta and (1 - cos(theta)) / theta^2
		 * with the raw vector w, not the unit axis. Both factors have a finite
		 * limit at w = 0, so the small-angle case uses the first terms of the
		 * Taylor series. The series is smooth, so Ceres gets a correct derivative
		 * at w = 0; a plain "copy R" branch would give a zero rotation Jacobian
		 * and stall the first step of the solver. */
		const T theta2 = w[0] * w[0] + w[1] * w[1] + w[2] * w[2];

		/* Skew matrix of w. */
		const T nx[9] = { T(0), -w[2], w[1],
			w[2], T(0), -w[0],
			-w[1], w[0], T(0) };

		/* N * N */
		T nxsq[9];
		for (int r = 0; r < 3; ++r)
			for (int c = 0; c < 3; ++c)
				nxsq[r * 3 + c] = nx[r * 3 + 0] * nx[0 * 3 + c] +
					nx[r * 3 + 1] * nx[1 * 3 + c] +
					nx[r * 3 + 2] * nx[2 * 3 + c];

		T sinth_over_theta, one_minus_costh_over_theta2;
		if (theta2 < T(1.0e-8)) {
			sinth_over_theta = T(1) - theta2 / T(6) + theta2 * theta2 / T(120);
			one_minus_costh_over_theta2 =
				T(0.5) - theta2 / T(24) + theta2 * theta2 / T(720);
		}
		else {
			const T theta = sqrt(theta2);
			sinth_over_theta = sin(theta) / theta;
			one_minus_costh_over_theta2 =
				(T(1) - cos(theta)) / theta2;
		}

		/* Small rotation dR = I + a * N + b * N * N. */
		T dR[9];
		for (int r = 0; r < 3; ++r)
			for (int c = 0; c < 3; ++c)
				dR[r * 3 + c] = (r == c ? T(1) : T(0)) +
					sinth_over_theta * nx[r * 3 + c] +
					one_minus_costh_over_theta2 * nxsq[r * 3 + c];

		/* Rnew = dR * R */
		for (int r = 0; r < 3; ++r)
			for (int c = 0; c < 3; ++c)
				Rnew[r * 3 + c] = dR[r * 3 + 0] * T(R[0 * 3 + c]) +
					dR[r * 3 + 1] * T(R[1 * 3 + c]) +
					dR[r * 3 + 2] * T(R[2 * 3 + c]);
	}


	/* Project one point with one camera. This is the templated form of
	 * sfm_project_rd(), so Ceres can differentiate it.
	 *
	 * camera  the initial camera (R, t, f, the known intrinsics and the scales)
	 * cam     the camera parameters of the problem:
	 *         [ t0 t1 t2 | w0 w1 w2 | f | k0 k1 ], with f only when the focal
	 *         length is free and k only when the distortion is estimated
	 * pt      the 3D point
	 * opt     which parameters are free
	 * p       output: the image point in pixels, origin at the image center */
	template <typename T>
	static void project_point_t(const camera_params_t &camera, const T *cam,
		const T *pt, const projection_options_t &opt, T *p)
	{
		/* Rotation R * (b - t), or R * b + t when t is the world-to-camera shift. */
		T Rnew[9];
		rot_update_t(camera.R, cam + 3, Rnew);

		T b_cam[3];
		if (!opt.explicit_camera_centers) {
			for (int r = 0; r < 3; ++r)
				b_cam[r] = Rnew[r * 3 + 0] * pt[0] + Rnew[r * 3 + 1] * pt[1] +
					Rnew[r * 3 + 2] * pt[2] + cam[r];
		}
		else {
			const T b2[3] = { pt[0] - cam[0], pt[1] - cam[1], pt[2] - cam[2] };
			for (int r = 0; r < 3; ++r)
				b_cam[r] = Rnew[r * 3 + 0] * b2[0] + Rnew[r * 3 + 1] * b2[1] +
					Rnew[r * 3 + 2] * b2[2];
		}

		T x, y;
		if (!camera.known_intrinsics) {
			const T f = opt.est_focal_length ? cam[6] / T(opt.f_scale) : T(camera.f);

			x = -b_cam[0] * f / b_cam[2];
			y = -b_cam[1] * f / b_cam[2];

			if (opt.estimate_distortion) {
				/* The radius is measured in units of 1 / f, so the coefficients do
				 * not depend on the image size. */
				const int ki = opt.est_focal_length ? 7 : 6;
				const T k1 = cam[ki] / T(opt.k_scale);
				const T k2 = cam[ki + 1] / T(opt.k_scale);
				const T rsq = (x * x + y * y) / (f * f);
				const T factor = T(1) + k1 * rsq + k2 * rsq * rsq;
				x *= factor;
				y *= factor;
			}
		}
		else {
			/* The intrinsics come from a calibration file, so they are constant and
			 * the distortion terms of the problem are not used. */
			const T x_n = -b_cam[0] / b_cam[2];
			const T y_n = -b_cam[1] / b_cam[2];
			const T rsq = x_n * x_n + y_n * y_n;

			const double *k = camera.k_known;
			const T factor = T(1) + T(k[0]) * rsq + T(k[1]) * rsq * rsq +
				T(k[4]) * rsq * rsq * rsq;

			const T dx_x = T(2 * k[2]) * x_n * y_n + T(k[3]) * (rsq + T(2) * x_n * x_n);
			const T dx_y = T(k[2]) * (rsq + T(2) * y_n * y_n) + T(2 * k[3]) * x_n * y_n;

			const T x_d = x_n * factor + dx_x;
			const T y_d = y_n * factor + dx_y;

			const double *K = camera.K_known;
			x = T(K[0]) * x_d + T(K[1]) * y_d + T(K[2]);
			y = T(K[4]) * y_d + T(K[5]);
		}

		p[0] = x;
		p[1] = y;
	}


	/* One observation of the bundle adjustment: the predicted image point of a 3D
	 * point in one camera, minus the measured point. */
	template <int CNP>
	struct ProjectionCost {
		const camera_params_t *camera;   /* initial camera of this observation */
		projection_options_t options;    /* which parameters are free */
		double measured[2];              /* the observed image point */

		template <typename T>
		bool operator()(const T *const cam, const T *const pt, T *residual) const {
			T p[2];
			project_point_t(*camera, cam, pt, options, p);
			residual[0] = p[0] - T(measured[0]);
			residual[1] = p[1] - T(measured[1]);
			return true;
		}
	};


	/* One camera constraint: scale * (value - target). The parameter stays near
	 * the target, with the square of the scale as its strength.
	 *
	 * The old solver added 'weight * diff * diff' to the cost, so bundle_adjustment()
	 * passes the square root of the weight as the scale. camera_refine() passes the
	 * weight itself, because its residuals have the weight in front of the distance. */
	class CameraConstraintCost : public ceres::CostFunction {
	public:
		CameraConstraintCost(int cnp, int index, double scale, double target)
			: cnp_(cnp), index_(index), scale_(scale), target_(target)
		{
			set_num_residuals(1);
			mutable_parameter_block_sizes()->push_back(cnp);
		}

		bool Evaluate(double const *const *parameters, double *residuals,
			double **jacobians) const override
		{
			const double *cam = parameters[0];
			residuals[0] = scale_ * (cam[index_] - target_);

			if (jacobians && jacobians[0]) {
				double *jac = jacobians[0];
				for (int i = 0; i < cnp_; ++i)
					jac[i] = 0.0;
				jac[index_] = scale_;
			}
			return true;
		}

	private:
		int cnp_;
		int index_;
		double scale_;
		double target_;
	};


	/* One point constraint: the point stays near a fixed position. The scale is
	 * the square root of the weight, because the old solver added weight * diff^2
	 * to the cost. */
	class PointConstraintCost : public ceres::CostFunction {
	public:
		PointConstraintCost(double scale, const double *target)
			: scale_(scale)
		{
			set_num_residuals(3);
			mutable_parameter_block_sizes()->push_back(3);
			for (int i = 0; i < 3; ++i)
				target_[i] = target[i];
		}

		bool Evaluate(double const *const *parameters, double *residuals,
			double **jacobians) const override
		{
			const double *pt = parameters[0];
			for (int i = 0; i < 3; ++i)
				residuals[i] = scale_ * (pt[i] - target_[i]);

			if (jacobians && jacobians[0]) {
				double *jac = jacobians[0];
				for (int r = 0; r < 3; ++r)
					for (int c = 0; c < 3; ++c)
						jac[r * 3 + c] = (r == c) ? scale_ : 0.0;
			}
			return true;
		}

	private:
		double scale_;
		double target_[3];
	};


	/* Build the cost term of one observation. The size of the camera block (6, 7,
	 * 8 or 9) decides which template is used. */
	template <int CNP>
	static ceres::CostFunction *make_projection_cost(const camera_params_t *camera,
		const projection_options_t &options, double mx, double my)
	{
		ProjectionCost<CNP> *cost = new ProjectionCost<CNP>();
		cost->camera = camera;
		cost->options = options;
		cost->measured[0] = mx;
		cost->measured[1] = my;
		return new ceres::AutoDiffCostFunction<ProjectionCost<CNP>, 2, CNP, 3>(cost);
	}


	static ceres::CostFunction *create_projection_cost(int cnp,
		const camera_params_t *camera, const projection_options_t &options,
		double mx, double my)
	{
		switch (cnp) {
		case 6: return make_projection_cost<6>(camera, options, mx, my);
		case 7: return make_projection_cost<7>(camera, options, mx, my);
		case 8: return make_projection_cost<8>(camera, options, mx, my);
		default: return make_projection_cost<9>(camera, options, mx, my);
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


	/* Refine the pose of a single camera, and optionally its focal length and its
	 * radial distortion, with a small dense Ceres problem. The 3D points do not
	 * move.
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
		if (num_points <= 0)
			return;

		/* The parameter vector is [ t0 t1 t2 | w0 w1 w2 | f | k0 k1 ]. The
		 * rotation correction w starts at zero, because the current rotation is the
		 * starting point. */
		const int cnp = (adjust_focal ? 7 : 6) + (estimate_distortion ? 2 : 0);

		double cam[9] = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
		cam[0] = params->t[0];
		cam[1] = params->t[1];
		cam[2] = params->t[2];
		if (adjust_focal)
			cam[6] = params->f;
		if (estimate_distortion) {
			cam[cnp - 2] = params->k[0];
			cam[cnp - 1] = params->k[1];
		}

		projection_options_t options;
		options.est_focal_length = adjust_focal;
		options.explicit_camera_centers = 1;
		options.estimate_distortion = estimate_distortion;
		options.f_scale = 1.0;
		options.k_scale = params->k_scale;

		ceres::Problem problem;
		problem.AddParameterBlock(cam, cnp);

		/* The points do not move, so every point block is constant. */
		std::vector<double> pts(3 * num_points);
		for (int i = 0; i < num_points; ++i) {
			double *pt = pts.data() + 3 * i;
			pt[0] = points[i].x;
			pt[1] = points[i].y;
			pt[2] = points[i].z;

			problem.AddParameterBlock(pt, 3);
			problem.SetParameterBlockConstant(pt);

			ceres::CostFunction *cost = create_projection_cost(cnp, params, options,
				projs[i].x, projs[i].y);
			problem.AddResidualBlock(cost, nullptr, cam, pt);
		}

		/* Soft constraint on the focal length: the residual grows with the
		 * distance from the wanted value. The weight is scaled by the number of
		 * points, so the constraint keeps the same strength relative to the data
		 * when the number of points changes. */
		if (adjust_focal && params->constrained[6]) {
			printf("[camera_refine] Constraining focal length to %0.3f "
				"(weight: %0.3f)\n",
				params->constraints[6],
				num_points * params->weights[6]);

			const double weight = 1.0 * num_points * params->weights[6];
			problem.AddResidualBlock(
				new CameraConstraintCost(cnp, 6, weight, params->constraints[6]),
				nullptr, cam);
			/* camera_refine() keeps the weight in front of the residual, as lmdif did. */
		}

		if (estimate_distortion) {
			/* Weak pull of k0 and k1 towards zero, so they cannot run away when
			 * the images do not need much distortion. */
			const double weight = 0.05 * num_points;
			problem.AddResidualBlock(
				new CameraConstraintCost(cnp, cnp - 2, weight, 0.0), nullptr, cam);
			problem.AddResidualBlock(
				new CameraConstraintCost(cnp, cnp - 1, weight, 0.0), nullptr, cam);
		}

		ceres::Solver::Options solver_options;
		solver_options.linear_solver_type = ceres::DENSE_QR;
		/* Short first steps, as in bundle_adjustment(). */
		solver_options.initial_trust_region_radius = 1.0;
		solver_options.max_num_iterations = 200;
		solver_options.function_tolerance = 1.0e-12;
		solver_options.gradient_tolerance = 1.0e-10;
		solver_options.parameter_tolerance = 1.0e-12;
		solver_options.minimizer_progress_to_stdout = false;
		solver_options.logging_type = ceres::SILENT;

		ceres::Solver::Summary summary;
		ceres::Solve(solver_options, &problem, &summary);

		/* Copy the result back: the translation is absolute, the rotation is the
		 * old one with the correction applied, the focal length and the distortion
		 * are the new values. */
		double Rnew[9];
		params->t[0] = cam[0];
		params->t[1] = cam[1];
		params->t[2] = cam[2];
		rot_update(params->R, cam + 3, Rnew);
		memcpy(params->R, Rnew, 9 * sizeof(double));

		if (adjust_focal)
			params->f = cam[6];

		if (estimate_distortion) {
			params->k[0] = cam[cnp - 2];
			params->k[1] = cam[cnp - 1];
		}
	}


	/* Run the bundle adjustment on all cameras and all points with Ceres Solver.
	 *
	 * num_pts            number of 3D points
	 * num_cameras        number of cameras
	 * ncons              number of leading cameras that stay fixed (the gauge)
	 * vmask              visibility mask, one byte per (point, camera) pair
	 * projections        measured image points, two doubles per visible pair
	 * est_focal_length   when non-zero, each camera gets its own focal length
	 * const_focal_length when non-zero, all cameras share one focal length
	 *                    (the value of the first camera is used)
	 * undistort          when non-zero, each camera also gets k0 and k1
	 * explicit_camera_centers  when non-zero, t is the camera center
	 * init_camera_params cameras in and out
	 * init_pts           3D points in and out
	 * use_constraints    when non-zero, apply the camera constraints
	 * use_point_constraints when non-zero, apply the point constraints
	 * pt_constraints     constraint position of every point (0,0,0 means none)
	 * pt_constraint_weight weight of the point constraints
	 * fix_points         when non-zero, only the cameras move
	 * eps2               stopping threshold of the solver
	 * Vout..Wout         not used by Ceres; the arguments stay for the old callers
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
		double *Uout, double *Wout)
	{
		if (num_cameras <= 0 || num_pts <= 0)
			return;

		/* The focal length enters the solver in thousands of pixels and the
		 * distortion is multiplied by 5, so both are of order one. The original
		 * values are restored at the end. */
		const double f_scale = 0.001;
		const double k_scale = 5.0;

		/* Number of parameters of one camera: pose, then focal length, then
		 * distortion. */
		const int cnp = (est_focal_length ? 7 : 6) + (undistort ? 2 : 0);

		/* One array holds the cameras first and then the points. Ceres gets one
		 * parameter block for each camera and each point; the blocks do not overlap. */
		std::vector<double> params(cnp * num_cameras + 3 * num_pts, 0.0);
		double *cam_base = params.data();
		double *pt_base = params.data() + cnp * num_cameras;

		for (int j = 0; j < num_cameras; ++j) {
			camera_params_t &camera = init_camera_params[j];

#ifdef TEST_FOCAL
			camera.f_scale = f_scale;
			camera.k_scale = k_scale;
#else
			camera.f_scale = 1.0;
			camera.k_scale = 1.0;
#endif

			double *cam = cam_base + cnp * j;

			/* Translation. */
			cam[0] = camera.t[0];
			cam[1] = camera.t[1];
			cam[2] = camera.t[2];

			/* Rotation correction: starts at zero. */
			cam[3] = 0.0;
			cam[4] = 0.0;
			cam[5] = 0.0;

			int index = 6;
			if (est_focal_length) {
				cam[6] = camera.f * camera.f_scale;
				index = 7;
			}

			if (undistort) {
				cam[index] = camera.k[0] * camera.k_scale;
				cam[index + 1] = camera.k[1] * camera.k_scale;
			}
		}

		for (int i = 0; i < num_pts; ++i) {
			double *pt = pt_base + 3 * i;
			pt[0] = init_pts[i].x;
			pt[1] = init_pts[i].y;
			pt[2] = init_pts[i].z;
		}

		projection_options_t options;
		options.est_focal_length = est_focal_length;
		options.explicit_camera_centers = explicit_camera_centers;
		options.estimate_distortion = undistort;
		options.f_scale = f_scale;
		options.k_scale = k_scale;

		ceres::Problem problem;

		for (int j = 0; j < num_cameras; ++j) {
			double *cam = cam_base + cnp * j;
			problem.AddParameterBlock(cam, cnp);

			/* The leading cameras keep the gauge (position, rotation and scale). */
			if (j < ncons)
				problem.SetParameterBlockConstant(cam);
		}

		for (int i = 0; i < num_pts; ++i) {
			double *pt = pt_base + 3 * i;
			problem.AddParameterBlock(pt, 3);
			if (fix_points)
				problem.SetParameterBlockConstant(pt);
		}

		/* Camera constraints. A constraint is a target value plus a weight. When
		 * the focal length or the distortion are scaled above, the target and the
		 * weight must be scaled in the same way: the weight of a scaled value
		 * x' = s * x grows with 1 / s^2, because the residual is
		 * weight * (x' - target'). */
		if (use_constraints) {
			for (int j = 0; j < num_cameras; ++j) {
				const camera_params_t &camera = init_camera_params[j];
				double *cam = cam_base + cnp * j;

				for (int c = 0; c < cnp; ++c) {
					if (!camera.constrained[c])
						continue;

					double target = camera.constraints[c];
					double weight = camera.weights[c];

					if (c == 6 && est_focal_length) {
						target *= f_scale;
						weight *= (1.0 / (f_scale * f_scale));
					}
					else if (undistort && (c == 7 || c == 8)) {
						target *= k_scale;
						weight *= (1.0 / (k_scale * k_scale));
					}

					/* The old solver added weight * diff^2 to the cost, so the square
					 * root of the weight is the scale of the residual. */
					problem.AddResidualBlock(
						new CameraConstraintCost(cnp, c, std::sqrt(weight), target),
						nullptr, cam);
				}
			}
		}

		/* Point constraints pull a 3D point to a fixed position. A constraint of
		 * (0, 0, 0) means that the point is free. The points do not move when
		 * fix_points is set, so the constraints are not needed then. */
		if (use_point_constraints && !fix_points) {
			for (int i = 0; i < num_pts; ++i) {
				if (pt_constraints[i].x == 0.0 && pt_constraints[i].y == 0.0 &&
					pt_constraints[i].z == 0.0)
					continue;

				/* The old solver used weight * nvis as the strength of the constraint,
				 * where nvis is the number of cameras that see the point. */
				int nvis = 0;
				for (int j = 0; j < num_cameras; ++j)
					nvis += vmask[i * num_cameras + j] ? 1 : 0;

				const double target[3] = { pt_constraints[i].x,
					pt_constraints[i].y, pt_constraints[i].z };
				problem.AddResidualBlock(
					new PointConstraintCost(std::sqrt(pt_constraint_weight * nvis), target),
					nullptr, pt_base + 3 * i);
			}
		}

		/* One residual block for every visible (point, camera) pair. The measured
		 * points are packed in the order of the mask. */
		int observation = 0;
		for (int i = 0; i < num_pts; ++i) {
			for (int j = 0; j < num_cameras; ++j) {
				if (!vmask[i * num_cameras + j])
					continue;

				const double mx = projections[2 * observation + 0];
				const double my = projections[2 * observation + 1];
				++observation;

				ceres::CostFunction *cost = create_projection_cost(cnp,
					init_camera_params + j, options, mx, my);
				problem.AddResidualBlock(cost, nullptr,
					cam_base + cnp * j, pt_base + 3 * i);
			}
		}

		/* The camera block is small compared with the number of points, so the
		 * dense Schur complement is the right choice here. */
		ceres::Solver::Options solver_options;
		solver_options.linear_solver_type = ceres::DENSE_SCHUR;
		/* Dogleg does not fail when the normal equations are rank deficient: it
		 * falls back to the gradient direction. Levenberg-Marquardt stops with a
		 * failed step in that case and leaves the cameras at a wrong focal length. */
		solver_options.trust_region_strategy_type = ceres::DOGLEG;
		/* The rotation is a small increment that is applied to the camera. A
		 * large first step can rotate a camera by more than 90 degrees and send
		 * the problem to a wrong solution, so the first steps stay short. */
		solver_options.initial_trust_region_radius = 1.0;
		solver_options.max_num_iterations = 150;
		solver_options.function_tolerance = eps2;
		solver_options.gradient_tolerance = 1.0e-12;
		solver_options.parameter_tolerance = 1.0e-12;
		solver_options.minimizer_progress_to_stdout = false;
		solver_options.logging_type = ceres::SILENT;
		solver_options.num_threads = 1;

		ceres::Solver::Summary summary;
		ceres::Solve(solver_options, &problem, &summary);

		printf("[run_sfm] Number of iterations: %d\n", (int)summary.iterations.size());

		/* Copy the result back into the cameras. The parameter vector holds the
		 * absolute translation and center, not an increment. The rotation is the
		 * old rotation with the correction w applied on the left. The focal length
		 * and the distortion are divided by their scale. */
		for (int j = 0; j < num_cameras; ++j) {
			camera_params_t &camera = init_camera_params[j];
			double *cam = cam_base + cnp * j;

			/* Translation */
			camera.t[0] = cam[0];
			camera.t[1] = cam[1];
			camera.t[2] = cam[2];

			/* Rotation */
			double Rnew[9];
			rot_update(camera.R, cam + 3, Rnew);
			memcpy(camera.R, Rnew, 9 * sizeof(double));

			int index = 6;
			if (est_focal_length) {
				camera.f = cam[6] / camera.f_scale;
				index = 7;
			}

			if (undistort) {
				camera.k[0] = cam[index] / camera.k_scale;
				camera.k[1] = cam[index + 1] / camera.k_scale;
			}

#ifdef TEST_FOCAL
			camera.f_scale = 1.0;
			camera.k_scale = 1.0;
#endif
		}

		for (int i = 0; i < num_pts; ++i) {
			const double *pt = pt_base + 3 * i;
			init_pts[i].x = pt[0];
			init_pts[i].y = pt[1];
			init_pts[i].z = pt[2];
		}

		/* The output arrays of the old sparse solver are not produced by Ceres. */
		(void)Vout;
		(void)Sout;
		(void)Uout;
		(void)Wout;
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


	/* Split a 3x3 matrix A into K * R, with K upper triangular and R with
	 * orthonormal rows (a rotation, up to the overall sign).
	 *
	 * A  3x3 matrix, row-major, input
	 * K  3x3 upper triangular matrix, output
	 * R  3x3 matrix with orthonormal rows, output
	 *
	 * The rows are orthogonalised from the last to the first, so A = K * R holds.
	 * The projection of A is the projection of K * R; the offset of the principal
	 * point is then K[2] / K[8] on x and K[5] / K[8] on y, in pixels. */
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
		 * does not change, and R becomes a rotation. K[8] is then negative, so
		 * fix_intrinsics() flips the signs in the usual way. */
		const double det = matrix_determinant3(R);
		if (det < 0.0) {
			for (int i = 0; i < 3; ++i) {
				R[6 + i] = -R[6 + i];
			}
			K[2] = -K[2];
			K[5] = -K[5];
			K[8] = -K[8];
		}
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
		int image_width, int image_height,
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

		/* K keeps the principal point of the projection matrix in K[2] and K[5].
		 * R has orthonormal rows, so it is a rotation up to the overall sign. */
		rq3_upper(KRinit, Kinit, Rinit);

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

		/* Test every pair. A point behind the camera makes the projection
		 * meaningless, so those points are counted separately. */
		auto verify_pose = [&](double *Rcand, double *Kcand, double *tcand,
			bool report) -> bool {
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

				if (diff < proj_estimation_threshold_weak) {
					inliers_weak.push_back(j);
				}
				else {
					if (report)
						printf("[FindAndVerifyCamera] Removing point [%d] "
							"(reproj. error = %0.3f)\n", idxs_solve[j], diff);
					outliers.push_back(j);
				}

				// EDIT!!!
				if (q[2] > 0.0)
					num_behind++;  /* Cheirality constraint violated */
			}

			if (num_behind >= 0.9 * num_points) {
				if (report)
					printf("[FindAndVerifyCamera] Error: camera is pointing "
						"away from scene\n");
				return false;
			}

			return true;
		};

		/* K is upper triangular, so K[2] and K[5] are the principal point that the
		 * projection matrix needs, in pixels. The pairs were measured with the
		 * origin at the image centre, so the principal point of a normal camera is
		 * close to zero. A rotation cannot hold an off-centre principal point: the
		 * offset then shows up as a shear of the rows of R, and a camera with
		 * sheared rows projects with a focal length that is far too long.
		 *
		 * So the pose of the exact decomposition is used when the estimated
		 * principal point lies inside the image. The refinement then starts from
		 * a real rotation, and the offset that the camera drops is one that a real
		 * lens can have. An offset outside the image is impossible: the sheared
		 * pose is kept in that case. */
		const double cx = Kinit[2] / Kinit[8];
		const double cy = Kinit[5] / Kinit[8];
		const double max_shift_x = MAX_PRINCIPAL_POINT_SHIFT * (double)image_width;
		const double max_shift_y = MAX_PRINCIPAL_POINT_SHIFT * (double)image_height;

		/* The exact decomposition of P: a rotation, and the principal point in
		 * K. It projects the pairs in the same way as P does. */
		double Korth[9], Rorth[9], torth[3];
		memcpy(Korth, Kinit, sizeof(double) * 9);
		memcpy(Rorth, Rinit, sizeof(double) * 9);
		memcpy(torth, tinit, sizeof(double) * 3);

		/* The sheared pose: P divided by the diagonal of K. Its projection is the
		 * same, but its rows are not orthonormal, so it holds the offset of the
		 * principal point as a shear. */
		double Kshear[9] = { Kinit[0], 0.0, 0.0,
			0.0, Kinit[4], 0.0,
			0.0, 0.0, 1.0 };
		double Rshear[9], tshear[3];
		{
			double Kshear_inv[9], Ps[12];
			matrix_invert(3, Kshear, Kshear_inv);
			matrix_product(3, 3, 3, 4, Kshear_inv, P, Ps);
			Rshear[0] = Ps[0]; Rshear[1] = Ps[1]; Rshear[2] = Ps[2];
			Rshear[3] = Ps[4]; Rshear[4] = Ps[5]; Rshear[5] = Ps[6];
			Rshear[6] = Ps[8]; Rshear[7] = Ps[9]; Rshear[8] = Ps[10];
			tshear[0] = Ps[3]; tshear[1] = Ps[7]; tshear[2] = Ps[11];
		}

		const bool small_shift =
			fabs(cx) <= max_shift_x && fabs(cy) <= max_shift_y;

		printf("[FindAndVerifyCamera] Principal point (%.1f, %.1f) px, "
			"image %dx%d: %s pose\n",
			cx, cy, image_width, image_height,
			small_shift ? "rotation" : "sheared");
		fflush(stdout);

		bool pose_ok = false;
		if (small_shift && matrix_determinant3(Rorth) > 0.0) {
			pose_ok = verify_pose(Rorth, Korth, torth, false);
			if (pose_ok) {
				memcpy(Kinit, Korth, sizeof(double) * 9);
				memcpy(Rinit, Rorth, sizeof(double) * 9);
				memcpy(tinit, torth, sizeof(double) * 3);
			}
		}

		if (!pose_ok) {
			inliers.clear();
			inliers_weak.clear();
			outliers.clear();

			memcpy(Kinit, Kshear, sizeof(double) * 9);
			memcpy(Rinit, Rshear, sizeof(double) * 9);
			memcpy(tinit, tshear, sizeof(double) * 3);

			pose_ok = verify_pose(Rinit, Kinit, tinit, true);
			if (!pose_ok)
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