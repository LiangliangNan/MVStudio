#include "camera.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <vector>

#include "../../3rd_party/mvglib/matrix_driver.h"


namespace sfm {

	void get_intrinsics(const camera_params_t &camera, double *K) {
		if (!camera.known_intrinsics) {
			K[0] = camera.f;  K[1] = 0.0;       K[2] = 0.0;
			K[3] = 0.0;       K[4] = camera.f;  K[5] = 0.0;
			K[6] = 0.0;       K[7] = 0.0;       K[8] = 1.0;
		}
		else {
			memcpy(K, camera.K_known, 9 * sizeof(double));
		}
	}


	double compute_ray_angle(easy3d::dvec2 p, easy3d::dvec2 q,
		const camera_params_t &cam1, const camera_params_t &cam2)
	{
		double K1[9], K2[9];
		get_intrinsics(cam1, K1);
		get_intrinsics(cam2, K2);

		double K1_inv[9], K2_inv[9];
		matrix_invert(3, K1, K1_inv);
		matrix_invert(3, K2, K2_inv);

		double p3[3] = { p.x, p.y, 1.0 };
		double q3[3] = { q.x, q.y, 1.0 };

		double p3_norm[3], q3_norm[3];
		matrix_product331(K1_inv, p3, p3_norm);
		matrix_product331(K2_inv, q3, q3_norm);

		easy3d::dvec2 p_norm(p3_norm[0] / p3_norm[2], p3_norm[1] / p3_norm[2]);
		easy3d::dvec2 q_norm(q3_norm[0] / q3_norm[2], q3_norm[1] / q3_norm[2]);

		double R1_inv[9], R2_inv[9];
		matrix_transpose(3, 3, (double *)cam1.R, R1_inv);
		matrix_transpose(3, 3, (double *)cam2.R, R2_inv);

		double pv[3] = { p_norm.x, p_norm.y, -1.0 };
		double qv[3] = { q_norm.x, q_norm.y, -1.0 };

		double Rpv[3], Rqv[3];
		matrix_product331(R1_inv, pv, Rpv);
		matrix_product331(R2_inv, qv, Rqv);

		double p_w[3], q_w[3];
		matrix_sum(3, 1, 3, 1, Rpv, (double *)cam1.t, p_w);
		matrix_sum(3, 1, 3, 1, Rqv, (double *)cam2.t, q_w);

		/* Subtract out the camera center */
		double p_vec[3], q_vec[3];
		matrix_diff(3, 1, 3, 1, p_w, (double *)cam1.t, p_vec);
		matrix_diff(3, 1, 3, 1, q_w, (double *)cam2.t, q_vec);

		double dot;
		matrix_product(1, 3, 3, 1, p_vec, q_vec, &dot);

		double mag = matrix_norm(3, 1, p_vec) * matrix_norm(3, 1, q_vec);
		double ddm = dot / mag;
		ddm = std::min(std::max(ddm, -1.0 + 1.0e-8), 1.0 - 1.0e-8);
		return acos(ddm);
	}


	bool check_cheirality(easy3d::dvec3 p, const camera_params_t &camera)
	{
		double pt[3] = { p.x, p.y, p.z };
		pt[0] -= camera.t[0];
		pt[1] -= camera.t[1];
		pt[2] -= camera.t[2];

		double cam[3];
		matrix_product(3, 3, 3, 1, (double *)camera.R, pt, cam);

		return cam[2] < 0.0;
	}


	void invert_distortion(int n_in, int n_out, double r0, double r1,
		double *k_in, double *k_out)
	{
		const int NUM_SAMPLES = 20;

		const int num_eqns = NUM_SAMPLES;
		const int num_vars = n_out;

		std::vector<double> A(num_eqns * num_vars, 0.0);
		std::vector<double> b(num_eqns, 0.0);

		for (int i = 0; i < NUM_SAMPLES; i++) {
			double t = r0 + i * (r1 - r0) / (NUM_SAMPLES - 1);

			double p = 1.0;
			double a = 0.0;
			for (int j = 0; j < n_in; j++) {
				a += p * k_in[j];
				p = p * t;
			}

			double ap = 1.0;
			for (int j = 0; j < n_out; j++) {
				A[i * num_vars + j] = ap;
				ap = ap * a;
			}

			b[i] = t;
		}

		dgelsy_driver(A.data(), b.data(), k_out, num_eqns, num_vars, 1);
	}


	easy3d::dvec2 undistort_normalized_point(easy3d::dvec2 p, const camera_params_t &camera)
	{
		double r = p.length();
		if (r == 0.0)
			return p;

		double t = 1.0;
		double a = 0.0;
		for (int i = 0; i < POLY_INVERSE_DEGREE; i++) {
			a += t * camera.k_inv[i];
			t = t * r;
		}

		double factor = a / r;
		return (factor * p);
	}

}
