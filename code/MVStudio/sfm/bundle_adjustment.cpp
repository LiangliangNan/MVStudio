#include "bundle_adjustment.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <vector>

#include <ceres/ceres.h>
#include "../../3rd_party/mvglib/matrix_driver.h"


namespace sfm {

	/* The focal length is divided by 1000 and the distortion is multiplied by 5
	 * before the solver sees them, so every parameter is close to 1. The scales
	 * are undone after the solve. */
	constexpr double kFocalScale = 0.001;
	constexpr double kKScale = 5.0;

	/* The settings of the projection model. Every Ceres cost term holds a copy of
	 * these values. */
	struct projection_options_t {
		int est_focal_length;          // is the focal length a free parameter?
		int explicit_camera_centers;   // is t the camera center?
		int estimate_distortion;       // are k0 and k1 free parameters?
		double f_scale;                // scale of the focal length in the vector
		double k_scale;                // scale of the distortion in the vector
	};


	/* Rotate R by the small rotation w, with the Rodrigues formula. This is the
	 * templated form of rot_update(), so Ceres can differentiate it. The series
	 * form stays smooth at w = 0, so the derivative is correct there. */
	template <typename T>
	static void rot_update_t(const double *R, const T *w, T *Rnew) {
		using std::sqrt;
		using std::sin;
		using std::cos;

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
		/* R * (b - t) when t is the camera centre, or R * b + t when t is the
		 * world-to-camera shift. */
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
		const camera_params_t *camera;
		projection_options_t options;
		double measured[2];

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
	 * the target, with the square of the scale as its strength. */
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


	easy3d::dvec2 sfm_project_final(const camera_params_t *params, easy3d::dvec3 pt,
		int explicit_camera_centers, int undistort)
	{
		double b_cam[3], b_proj[3];
		double b[3] = { pt.x, pt.y, pt.z };

		if (!explicit_camera_centers) {
			matrix_product331((double *)params->R, b, b_cam);
			b_cam[0] += params->t[0];
			b_cam[1] += params->t[1];
			b_cam[2] += params->t[2];
		}
		else {
			double b2[3];
			b2[0] = b[0] - params->t[0];
			b2[1] = b[1] - params->t[1];
			b2[2] = b[2] - params->t[2];
			matrix_product331((double *)params->R, b2, b_cam);
		}

		if (!params->known_intrinsics) {
			b_proj[0] = b_cam[0] * params->f;
			b_proj[1] = b_cam[1] * params->f;
			b_proj[2] = b_cam[2];

			b_proj[0] /= -b_proj[2];
			b_proj[1] /= -b_proj[2];

			if (undistort) {
				double rsq =
					(b_proj[0] * b_proj[0] + b_proj[1] * b_proj[1]) /
					(params->f * params->f);
				double factor = 1.0 + params->k[0] * rsq + params->k[1] * rsq * rsq;

				b_proj[0] *= factor;
				b_proj[1] *= factor;
			}
		}
		else {
			double x_n = -b_cam[0] / b_cam[2];
			double y_n = -b_cam[1] / b_cam[2];

			const double *k = params->k_known;
			double rsq = x_n * x_n + y_n * y_n;
			double factor = 1.0 + k[0] * rsq +
				k[1] * rsq * rsq + k[4] * rsq * rsq * rsq;

			double dx_x = 2 * k[2] * x_n * y_n + k[3] * (rsq + 2 * x_n * x_n);
			double dx_y = k[2] * (rsq + 2 * y_n * y_n) + 2 * k[3] * x_n * y_n;

			double x_d = x_n * factor + dx_x;
			double y_d = y_n * factor + dx_y;

			const double *K = params->K_known;
			b_proj[0] = K[0] * x_d + K[1] * y_d + K[2];
			b_proj[1] = K[4] * y_d + K[5];
		}

		return easy3d::dvec2(b_proj[0], b_proj[1]);
	}


	/* Compute an updated rotation matrix given the initial rotation (R) and the
	 * correction (w). w is a rotation vector: its direction is the axis and its
	 * length is the angle in radians. */
	static void rot_update(double *R, double *w, double *Rnew)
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


	void sfm_project_rd(camera_params_t *init, double *K, double *k,
		double *R, double *dt, double *b, double *p,
		int undistort, int explicit_camera_centers)
	{
		double b_cam[3];

		if (!explicit_camera_centers) {
			matrix_product331(R, b, b_cam);
			b_cam[0] += dt[0];
			b_cam[1] += dt[1];
			b_cam[2] += dt[2];
		}
		else {
			double b2[3];
			b2[0] = b[0] - dt[0];
			b2[1] = b[1] - dt[1];
			b2[2] = b[2] - dt[2];
			matrix_product331(R, b2, b_cam);
		}

		if (!init->known_intrinsics) {
			p[0] = -b_cam[0] * K[0] / b_cam[2];
			p[1] = -b_cam[1] * K[0] / b_cam[2];
		}
		else {
			double x_n = -b_cam[0] / b_cam[2];
			double y_n = -b_cam[1] / b_cam[2];

			double *k_known = init->k_known;
			double rsq = x_n * x_n + y_n * y_n;
			double factor = 1.0 + k_known[0] * rsq +
				k_known[1] * rsq * rsq + k_known[4] * rsq * rsq * rsq;

			double dx_x = 2 * k_known[2] * x_n * y_n + k_known[3] * (rsq + 2 * x_n * x_n);
			double dx_y = k_known[2] * (rsq + 2 * y_n * y_n) + 2 * k_known[3] * x_n * y_n;

			double x_d = x_n * factor + dx_x;
			double y_d = y_n * factor + dx_y;

			double *K_known = init->K_known;
			p[0] = K_known[0] * x_d + K_known[1] * y_d + K_known[2];
			p[1] = K_known[4] * y_d + K_known[5];
		}

		/* Apply radial distortion */
		if (undistort) {
			double k1 = k[0] / init->k_scale;
			double k2 = k[1] / init->k_scale;

			double rsq = (p[0] * p[0] + p[1] * p[1]) / (K[0] * K[0]);
			double factor = 1.0 + k1 * rsq + k2 * rsq * rsq;

			p[0] *= factor;
			p[1] *= factor;
		}
	}


	void camera_refine(
		const std::vector<easy3d::dvec3> &points,
		const std::vector<easy3d::dvec2> &projs,
		camera_params_t &params, int adjust_focal,
		int estimate_distortion)
	{
		const int num_points = (int)points.size();
		if (num_points <= 0)
			return;

		/* The parameter vector is [ t0 t1 t2 | w0 w1 w2 | f | k0 k1 ]. */
		const int cnp = (adjust_focal ? 7 : 6) + (estimate_distortion ? 2 : 0);

		double cam[9] = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
		cam[0] = params.t[0];
		cam[1] = params.t[1];
		cam[2] = params.t[2];
		if (adjust_focal)
			cam[6] = params.f;
		if (estimate_distortion) {
			cam[cnp - 2] = params.k[0];
			cam[cnp - 1] = params.k[1];
		}

		projection_options_t options;
		options.est_focal_length = adjust_focal;
		options.explicit_camera_centers = 1;
		options.estimate_distortion = estimate_distortion;
		options.f_scale = 1.0;
		options.k_scale = params.k_scale;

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

			ceres::CostFunction *cost = create_projection_cost(cnp, &params, options,
				projs[i].x, projs[i].y);
			problem.AddResidualBlock(cost, nullptr, cam, pt);
		}

		/* Soft constraint on the focal length. The weight is scaled by the number
		 * of points, so the constraint keeps the same strength relative to the data
		 * when the number of points changes. */
		if (adjust_focal && params.constrained[6]) {
			const double weight = 1.0 * num_points * params.weights[6];
			problem.AddResidualBlock(
				new CameraConstraintCost(cnp, 6, weight, params.constraints[6]),
				nullptr, cam);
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
		solver_options.initial_trust_region_radius = 1.0;
		solver_options.max_num_iterations = 200;
		solver_options.function_tolerance = 1.0e-12;
		solver_options.gradient_tolerance = 1.0e-10;
		solver_options.parameter_tolerance = 1.0e-12;
		solver_options.minimizer_progress_to_stdout = false;
		solver_options.logging_type = ceres::SILENT;

		ceres::Solver::Summary summary;
		ceres::Solve(solver_options, &problem, &summary);

		/* Copy the result back. */
		double Rnew[9];
		params.t[0] = cam[0];
		params.t[1] = cam[1];
		params.t[2] = cam[2];
		rot_update(params.R, cam + 3, Rnew);
		memcpy(params.R, Rnew, 9 * sizeof(double));

		if (adjust_focal)
			params.f = cam[6];

		if (estimate_distortion) {
			params.k[0] = cam[cnp - 2];
			params.k[1] = cam[cnp - 1];
		}
	}


	void bundle_adjustment(int num_pts, int num_cameras, int ncons,
		std::vector<char> &vmask,
		std::vector<double> &projections,
		int est_focal_length,
		int undistort,
		int explicit_camera_centers,
		std::vector<camera_params_t> &init_camera_params,
		std::vector<easy3d::dvec3> &init_pts,
		int use_constraints,
		int fix_points,
		double eps2)
	{
		if (num_cameras <= 0 || num_pts <= 0)
			return;

		const double f_scale = kFocalScale;
		const double k_scale = kKScale;

		/* Number of parameters of one camera: pose, then focal length, then distortion. */
		const int cnp = (est_focal_length ? 7 : 6) + (undistort ? 2 : 0);

		/* One array holds the cameras first and then the points. */
		std::vector<double> params(cnp * num_cameras + 3 * num_pts, 0.0);
		double *cam_base = params.data();
		double *pt_base = params.data() + cnp * num_cameras;

		for (int j = 0; j < num_cameras; ++j) {
			camera_params_t &camera = init_camera_params[j];

			camera.f_scale = f_scale;
			camera.k_scale = k_scale;

			double *cam = cam_base + cnp * j;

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

		/* Camera constraints. When the focal length or the distortion are scaled
		 * above, the target and the weight must be scaled in the same way. */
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

					problem.AddResidualBlock(
						new CameraConstraintCost(cnp, c, std::sqrt(weight), target),
						nullptr, cam);
				}
			}
		}

		/* One residual block for every visible (point, camera) pair. */
		int observation = 0;
		for (int i = 0; i < num_pts; ++i) {
			for (int j = 0; j < num_cameras; ++j) {
				if (!vmask[i * num_cameras + j])
					continue;

				const double mx = projections[2 * observation + 0];
				const double my = projections[2 * observation + 1];
				++observation;

				ceres::CostFunction *cost = create_projection_cost(cnp,
					init_camera_params.data() + j, options, mx, my);
				problem.AddResidualBlock(cost, nullptr,
					cam_base + cnp * j, pt_base + 3 * i);
			}
		}

		/* The camera block is small compared with the number of points, so the
		 * dense Schur complement is the right choice here. Dogleg does not fail
		 * when the normal equations are rank deficient. */
		ceres::Solver::Options solver_options;
		solver_options.linear_solver_type = ceres::DENSE_SCHUR;
		solver_options.trust_region_strategy_type = ceres::DOGLEG;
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

		/* Copy the result back into the cameras. */
		for (int j = 0; j < num_cameras; ++j) {
			camera_params_t &camera = init_camera_params[j];
			double *cam = cam_base + cnp * j;

			camera.t[0] = cam[0];
			camera.t[1] = cam[1];
			camera.t[2] = cam[2];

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

			camera.f_scale = 1.0;
			camera.k_scale = 1.0;
		}

		for (int i = 0; i < num_pts; ++i) {
			const double *pt = pt_base + 3 * i;
			init_pts[i].x = pt[0];
			init_pts[i].y = pt[1];
			init_pts[i].z = pt[2];
		}
	}

}
