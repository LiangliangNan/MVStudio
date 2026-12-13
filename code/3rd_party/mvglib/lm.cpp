/*
 * The Levenberg-Marquardt drivers of the old geometry code.
 *
 * The callers (homography.cpp, fmatrix.cpp, triangulate.cpp) give a residual
 * callback in the form of minpack:
 *
 *   void fcn(double *x, double *residual, int m, int n, void *data);
 *
 * x has n values and residual has m values. This file runs that callback with
 * Ceres Solver, which takes the derivatives by finite differences. The two names
 * 'lmdif_driver' and 'lmdif_driver2' stay, so the callers do not change.
 */

#include "matrix_driver.h"

#include <ceres/ceres.h>

#include <vector>


namespace {

	/* The residual callback of the translated minpack code (lmdif.f):
	 * fcn(m, n, x, fvec, iflag). The callbacks of this folder keep their data in
	 * file globals and use 'iflag == 0' only for debug prints. */
	typedef void (*lmdif_function_t)(int *m, int *n, double *x, double *fvec,
		int *iflag);


	/* Calls the callback for one value of the parameters. */
	struct CallbackResidual {
		lmdif_function_t function;
		int m;
		int n;

		bool operator()(double const *const *parameters, double *residuals) const {
			int m_ = m;
			int n_ = n;
			int iflag = 1;   /* 1: no debug prints, continue */
			function(&m_, &n_, const_cast<double *>(parameters[0]), residuals, &iflag);
			return true;
		}
	};


	/* Minimize the sum of the squared residuals from xvec, with Ceres. */
	void solve(void *fcn, int m, int n, double *xvec, double tol) {
		if (!fcn || !xvec || n > m || n <= 0 || m <= 0) {
			printf("Error: lmdif called with n > m\n");
			return;
		}

		const lmdif_function_t function =
			reinterpret_cast<lmdif_function_t>(fcn);

		CallbackResidual *callback = new CallbackResidual();
		callback->function = function;
		callback->m = m;
		callback->n = n;

		ceres::DynamicNumericDiffCostFunction<CallbackResidual> *cost =
			new ceres::DynamicNumericDiffCostFunction<CallbackResidual>(callback);
		cost->SetNumResiduals(m);
		cost->AddParameterBlock(n);

		ceres::Problem problem;
		problem.AddResidualBlock(cost, nullptr, xvec);

		ceres::Solver::Options options;
		options.linear_solver_type = ceres::DENSE_QR;
		options.max_num_iterations = 200 * (n + 1);
		options.function_tolerance = tol;
		options.gradient_tolerance = tol;
		options.parameter_tolerance = tol;
		options.minimizer_progress_to_stdout = false;
		options.logging_type = ceres::SILENT;

		ceres::Solver::Summary summary;
		ceres::Solve(options, &problem, &summary);
	}

} // namespace


extern "C" {

	void lmdif_driver(void *fcn, int m, int n, double *xvec, double tol) {
		solve(fcn, m, n, xvec, tol);
	}

	void lmdif_driver2(void *fcn, int m, int n, double *xvec, double tol) {
		solve(fcn, m, n, xvec, tol);
	}

}
