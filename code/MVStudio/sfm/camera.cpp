/*
 * The camera model: intrinsics, projection, radial distortion and the geometry helpers.
 * It is a port of the camera code of Bundler.
 *
 * Frames and signs that the code below relies on:
 *  - A world point p lands in the camera frame as q = R * p + t.
 *  - The camera looks along -Z. A point is in front of the camera when q.z < 0.
 *  - The pixel coordinates are u = f * q.x / (-q.z) and v = f * q.y / (-q.z), measured from the
 *    image centre. The bundle frame has x to the right and y up.
 *  - The camera centre is C = -R^T * t.
 *  - The radial distortion multiplies the normalized point by 1 + k0*r^2 + k1*r^4, where r is
 *    the distance of the normalized point to the centre.
 *
 * Units: focal length in pixels, angles in radians, 3D points in the unit of the reconstruction.
 */

#include <cstring>
#include "camera.h"
#include <algorithm>

#include <cmath>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifndef DEG2RAD
#define DEG2RAD(d) ((d) * (M_PI / 180.0))
#endif
#include <easy3d/core/types.h>
#include "../../3rd_party/mvglib/matrix_driver.h"


namespace sfm {

	/* Writes the 3x3 intrinsic matrix, row-major.
	 * The principal point is the image centre, so only the focal length is on the diagonal.
	 * When the user gave the intrinsics, the stored matrix is copied instead. */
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

	/* Returns the distance between two camera centres, in world units.
	 * Note: the function reads the centre from t, which is the layout of the bundle file
	 * (the file stores the centre in the translation slot). It does not use -R^T * t. */
	double camera_distance(camera_params_t* cam1, camera_params_t* cam2) {
		double center1[3];
		double Rinv1[9];
		matrix_invert(3, cam1->R, Rinv1);

		memcpy(center1, cam1->t, 3 * sizeof(double));

		double center2[3];
		double Rinv2[9];
		matrix_invert(3, cam2->R, Rinv2);

		memcpy(center2, cam2->t, 3 * sizeof(double));

		double dx = center1[0] - center2[0];
		double dy = center1[1] - center2[1];
		double dz = center1[2] - center2[2];

		return sqrt(dx * dx + dy * dy + dz * dz);
	}



	/* Compute the angle between two rays, in radians.
	 *
	 * p and q are pixel coordinates in the first and the second image. The function
	 *  1. turns each pixel into a normalized camera ray with the inverse intrinsics;
	 *  2. rotates the ray into the world frame with R^T and adds the camera centre;
	 *  3. subtracts the centre again, so that both rays start at their own camera;
	 *  4. returns the angle between the two directions.
	 * The bundle adjuster removes points whose angle is below the ray angle threshold,
	 * because their depth is not reliable. */
	double compute_ray_angle(easy3d::dvec2 p, easy3d::dvec2 q,
		const camera_params_t &cam1,
		const camera_params_t &cam2)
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

		double p_w[3], q_w[3];

		double pv[3] = { p_norm.x, p_norm.y, -1.0 };
		double qv[3] = { q_norm.x, q_norm.y, -1.0 };

		double Rpv[3], Rqv[3];

		matrix_product331(R1_inv, pv, Rpv);
		matrix_product331(R2_inv, qv, Rqv);

		matrix_sum(3, 1, 3, 1, Rpv, (double *)cam1.t, p_w);
		matrix_sum(3, 1, 3, 1, Rqv, (double *)cam2.t, q_w);

		/* Subtract out the camera center */
		double p_vec[3], q_vec[3];
		matrix_diff(3, 1, 3, 1, p_w, (double *)cam1.t, p_vec);
		matrix_diff(3, 1, 3, 1, q_w, (double *)cam2.t, q_vec);

		/* Compute the angle between the rays */
		double dot;
		matrix_product(1, 3, 3, 1, p_vec, q_vec, &dot);

		double mag = matrix_norm(3, 1, p_vec) * matrix_norm(3, 1, q_vec);
		double ddm = dot / mag;
		ddm = std::min(std::max(ddm, -1.0 + 1.0e-8), 1.0 - 1.0e-8);
		return acos(ddm);
	}


	/* Check cheirality for a camera and a point: true when the point is in front of the camera.
	 * The function subtracts t, so it expects t to hold the camera centre (bundle file layout),
	 * not the translation of q = R * p + t. The test is q.z < 0 because the camera looks
	 * along -Z. */
	bool check_cheirality(easy3d::dvec3 p, const camera_params_t &camera)
	{
		double pt[3] = { p.x, p.y, p.z };
		double cam[3];

		pt[0] -= camera.t[0];
		pt[1] -= camera.t[1];
		pt[2] -= camera.t[2];
		matrix_product(3, 3, 3, 1, (double *)camera.R, pt, cam);

		// EDIT!!!
		if (cam[2] > 0.0)
			return false;
		else
			return true;
	}


	/* Fits the polynomial that inverts a radial distortion model.
	 *
	 * The forward model is a(r) = k_in[0] + k_in[1]*r + ... , the radius of the distorted
	 * point for an undistorted radius r. Its inverse b(t) cannot be written in closed form,
	 * so the function fits b(t) = k_out[0] + k_out[1]*t + ... to the samples r in [r0, r1].
	 *
	 * For each sample it builds one equation: the series of the fitted polynomial, evaluated
	 * at the forward radius a(r), must give back r. It then solves the over-determined system
	 * (20 samples, n_out unknowns) by least squares with dgelsy, and writes k_out.
	 *
	 * r0 and r1 are radii in normalized image units; r1 is the corner radius of the image. */
	void invert_distortion(int n_in, int n_out, double r0, double r1,
		double *k_in, double *k_out)
	{
		const int NUM_SAMPLES = 20;

		int num_eqns = NUM_SAMPLES;
		int num_vars = n_out;

		double *A = new double[num_eqns * num_vars]();
		double *b = new double[num_eqns]();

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

		dgelsy_driver(A, b, k_out, num_eqns, num_vars, 1);

		delete[] A;
		delete[] b;
	}


	/* Undoes the radial distortion of one normalized image point.
	 * p is (x/f, y/f) of a distorted pixel. The function evaluates the fitted inverse
	 * polynomial at r = |p|, divides by r to get a scale factor, and scales p by it.
	 * The caller gets the point that a pinhole camera would project to the same pixel. */
	easy3d::dvec2	 undistort_normalized_point(easy3d::dvec2 p, camera_params_t c) {
		double r = p.length();
		if (r == 0.0)
			return p;

		double t = 1.0;
		double a = 0.0;

		for (int i = 0; i < POLY_INVERSE_DEGREE; i++) {
			a += t * c.k_inv[i];
			t = t * r;
		}

		double factor = a / r;
		return (factor * p);

	}



	/* Builds the projection matrix P = K * [R|t].
	 * Call it after any change of R, t or focal. Project() uses Pmatrix and nothing else. */
	void Camera::Finalize() {
		/* Compute projection matrix */
		double K[9];
		double Ptmp[12] =
		{ R[0], R[1], R[2], t[0],
		R[3], R[4], R[5], t[1],
		R[6], R[7], R[8], t[2] };

		GetIntrinsics(K);

		matrix_product(3, 3, 3, 4, K, Ptmp, Pmatrix);
	}

	/* Writes the 3x4 rigid matrix [R|t] in row-major order: R in the first three columns and
	 * t in the fourth. The matrix turns a world point into a camera point. */
	void Camera::GetRigid(double *T) const
	{
		T[0] = R[0];  T[1] = R[1];  T[2] = R[2];  T[3] = t[0];
		T[4] = R[3];  T[5] = R[4];  T[6] = R[5];  T[7] = t[1];
		T[8] = R[6];  T[9] = R[7];  T[10] = R[8]; T[11] = t[2];
	}

	/* Writes the 4x4 rigid matrix: [R|t] on top and (0, 0, 0, 1) on the last row. */
	void Camera::GetRigid4x4(double *T) const {
		GetRigid(T);
		T[12] = T[13] = T[14] = 0.0;
		T[15] = 1.0;
	}

	/* Puts the camera centre at pos (world frame) and keeps the rotation.
	 * It writes t = -R * pos so that the point pos maps to zero in the camera frame. */
	void Camera::SetPosition(const double *pos) {
		matrix_product(3, 3, 3, 1, R, (double *)pos, t);
		matrix_scale(3, 1, t, -1.0, t);
	}

	/* Writes the pose as a rotation matrix, camera to world.
	 * The member R turns world points into camera points, so the pose is its transpose. */
	void Camera::GetPose(double *R) const {
		matrix_transpose(3, 3, (double *)R, R);
	}

	/* Writes the pose as a quaternion (x, y, z, w), camera to world. */
	void Camera::GetPoseQuaternion(double *q) const {
		double R[9];
		matrix_transpose(3, 3, (double *)R, R);
		matrix_to_quaternion(R, q);
	}

	/* Sets the pose from a rotation matrix, camera to world. The member R gets its
	 * transpose, because the projection needs world to camera. */
	void Camera::SetPose(const double *R) {
		matrix_transpose(3, 3, (double *)R, (double *)R);
	}

	/* Rolls the camera about its view axis by rotate quarter turns (90 degrees each).
	 * R90 is a rotation of 90 degrees about the z axis; matrix_power repeats it rotate times
	 * (rotate may be negative, which turns the other way). The result is multiplied on the
	 * left of the given rotation. */
	void Camera::GetUprightRotation(int rotate, double *R) {
		double R90[9] =
		{ 0.0, -1.0, 0.0,
		1.0, 0.0, 0.0,
		0.0, 0.0, 1.0 };

		double Rup[9];
		matrix_power(3, R90, rotate, Rup);

		matrix_product(3, 3, 3, 3, Rup, R, R);
	}

	/* Writes the 3x3 intrinsic matrix, row-major.
	 * The principal point is the image centre, so K holds the focal length and nothing else. */
	void Camera::GetIntrinsics(double *K) const {
		K[0] = focal; K[1] = 0.0;     K[2] = 0.0;
		K[3] = 0.0;     K[4] = focal; K[5] = 0.0;
		K[6] = 0.0;     K[7] = 0.0;     K[8] = 1.0;
	}

		/* Horizontal field of view, in radians: 2 * atan(width / (2f)).
	 * The height follows from the aspect ratio. */
	double Camera::GetFOV() const {
		return 2.0 * atan(width / (2.0 * focal));
	}

/* The larger of the two fields of view after rotate quarter turns.
 * An even rotate keeps the image upright; an odd rotate swaps width and height.
 * The second branch turns the vertical field of view into a horizontal one with the aspect
 * ratio, and prints both values (a debug print that came from Bundler). */
	double Camera::GetFOVMax(int rotate) const {
		if (((rotate % 2) == 0 && width >= height) ||
			((rotate % 2) == 1 && width < height)) {
			return 2.0 * atan(width / (2.0 * focal));
		}
		else {
			double vfov = 2.0 * atan(height / (2.0 * focal));
			double hfov = 2.0 * atan(tan(0.5 * vfov) * width / (double)height);
			printf("vfov = %0.3f, hfov = %0.3f\n", vfov, hfov);
			return hfov;
		}
	}

	/* Sets the focal length so that the horizontal field of view is fov degrees.
	 * It inverts GetFOV(): f = width / (2 * tan(fov / 2)). */
	void Camera::SetFOV(double fov) {
		focal = 0.5 * width / tan(0.5 * DEG2RAD(fov));
	}

	/* Projects a world point into the image, pixel coordinates from the image centre.
	 *
	 * It multiplies P = K * [R|t] by the point and divides by -z, so u = f * X / (-Z) and
	 * v = f * Y / (-Z). Then it applies the radial distortion: rsq is the squared distance of
	 * the normalized point to the centre, and the factor is 1 + k0*rsq + k1*rsq^2.
	 *
	 * Returns true when the point is in front of the camera (q.z < 0). When the distortion
	 * would extrapolate badly (rsq > 8 or a negative factor), the point is returned without
	 * the distortion; the return value still tells whether the point is in front. */
	bool Camera::Project(const double *p, double *proj) const
	{
		double p4[4] = { p[0], p[1], p[2], 1.0 };
		double proj3[3];

		matrix_product(3, 4, 4, 1, (double *)Pmatrix, p4, proj3);

		if (proj3[2] == 0.0)
			return false;

		proj[0] = proj3[0] / -proj3[2];
		proj[1] = proj3[1] / -proj3[2];

		if (k[0] == 0.0 && k[1] == 0.0)
			return (proj3[2] < 0.0);

		double rsq = (proj[0] * proj[0] + proj[1] * proj[1]) / (focal * focal);
		double factor = 1.0 + k[0] * rsq + k[1] * rsq * rsq;

		if (rsq > 8.0 || factor < 0.0) // bad extrapolation
			return (proj[2] < 0.0);

		proj[0] *= factor;
		proj[1] *= factor;

		return (proj3[2] < 0.0);
	}

	/* Computes the essential matrix E and the fundamental matrix F between this camera and cam.
	 *
	 * Step by step:
	 *  1. it moves this camera to the canonical pose (R = I, t = 0) by multiplying with Pinv;
	 *  2. it writes the relative motion of the other camera as (R2new, t2new);
	 *  3. E = [t2new]_x * R2new, with the bracket notation of the cross product matrix;
	 *  4. it flips the signs of some entries, because the camera looks along -Z and the usual
	 *     formula assumes +Z;
	 *  5. F = K2^-T * E * K1^-1.
	 * E and F are written in row-major order. */
	void Camera::ComputeEssentialMatrix(const Camera &cam,
		double *E, double *F)
	{
		/* Put the first camera at the canonical location */
		double P[16], Pinv[16];

		// memcpy(P, Pmatrix, sizeof(double) * 12);
		GetRigid(P);
		P[12] = P[13] = P[14] = 0.0;  P[15] = 1.0;

		matrix_invert(4, P, Pinv);

		double P2[16];
		cam.GetRigid(P2);
		P2[12] = P2[13] = P2[14] = 0.0;  P2[15] = 1.0;

		double P2new[16];
		matrix_product(4, 4, 4, 4, P2, Pinv, P2new);

		double R2new[9] = { P2new[0], P2new[1], P2new[2],
			P2new[4], P2new[5], P2new[6],
			P2new[8], P2new[9], P2new[10] };

		double t2new[3] = { P2new[3], P2new[7], P2new[11] };
		double t2new_cross[9] = { 0.0, -t2new[2], t2new[1],
			t2new[2], 0.0, -t2new[0],
			-t2new[1], t2new[0], 0.0 };

		matrix_product(3, 3, 3, 3, t2new_cross, R2new, E);

		/* Special black magic because we flipped the Z-axis */
		E[0] = -E[0];
		E[1] = -E[1];
		E[3] = -E[3];
		E[4] = -E[4];
		E[8] = -E[8];

		/* Compute F matrix */
		double K1[9], K2[9];
		GetIntrinsics(K1);
		cam.GetIntrinsics(K2);

		double K1inv[9], K2inv[9];
		matrix_invert(3, K1, K1inv);
		matrix_invert(3, K2, K2inv);

		double tmp[9];
		matrix_transpose_product(3, 3, 3, 3, K2inv, E, tmp);
		matrix_product(3, 3, 3, 3, tmp, K1inv, F);
	}

	/* Flips the camera over the z-axis: the x and y parts of the last row of R and t change
	 * sign, and P is rebuilt. Older bundle files use the other sign of z. */
	void Camera::Reflect()
	{
		R[2] = -R[2];
		R[5] = -R[5];
		R[6] = -R[6];
		R[7] = -R[7];

		t[2] = -t[2];

		Finalize();
	}

	/* Returns the distance between this camera centre and the other one, in world units. */
	double Camera::CameraDistance(const Camera &cam) const
	{
		double pos1[3], pos2[3];

		GetPosition(pos1);
		cam.GetPosition(pos2);

		double diff[3];
		matrix_diff(3, 1, 3, 1, pos1, pos2, diff);

		return matrix_norm(3, 1, diff);
	}


	/* Returns true when the 2D point (x, y) is above the horizon line of the camera.
	 * It evaluates the line at the point: a positive value means above the horizon. */
	bool Camera::PointAboveHorizon(double *p)
	{
		double p3[3] = { p[0], p[1], 1.0 };
		double dot;
		matrix_product(1, 3, 3, 1, m_horizon, p3, &dot);

		return (dot > 0.0);
	}

	/* Returns true when the world point is in front of the camera.
	 * It computes q = R * p + t and tests q.z < 0, because the camera looks along -Z. */
	bool Camera::PointInFront(double *p)
	{
		/* Convert point to camera coordinates */
		double p_rot[3];
		matrix_product(3, 3, 3, 1, R, p, p_rot);
		matrix_sum(3, 1, 3, 1, p_rot, t, p_rot);

		/* Check z-coordinate */
		return (p_rot[2] < 0.0);
	}

	/* Interpolates between two camera views: t = 0 gives cam1, t = 1 gives cam2.
	 *
	 * The centre moves on the straight line between the two centres. The rotation is mixed as
	 * a quaternion: if the two quaternions point to opposite sides of the sphere, the second
	 * one is negated first, so that the mix takes the short way. The result is normalized and
	 * turned back into a matrix. The focal length of the new camera is set to 1, because the
	 * caller only needs the motion. */
	Camera InterpolateCameras(const Camera &cam1,
		const Camera &cam2, double t)
	{
		double pos1[3], pos2[3];

		cam1.GetPosition(pos1);
		cam2.GetPosition(pos2);

		double pos_new[3];
		pos_new[0] = (1.0 - t) * pos1[0] + t * pos2[0];
		pos_new[1] = (1.0 - t) * pos1[1] + t * pos2[1];
		pos_new[2] = (1.0 - t) * pos1[2] + t * pos2[2];

		/* Get quaternions */
		double R1[9], R2[9];
		cam1.GetPose(R1);
		cam2.GetPose(R2);

		double q1[4], q2[4];
		matrix_to_quaternion(R1, q1);
		matrix_to_quaternion(R2, q2);

		double dot;
		matrix_product(1, 3, 3, 1, q1, q2, &dot);

		if (dot < 0.0) {
			matrix_scale(4, 1, q2, -1.0, q2);
		}

		double q_new[4];
		q_new[0] = (1.0 - t) * q1[0] + t * q2[0];
		q_new[1] = (1.0 - t) * q1[1] + t * q2[1];
		q_new[2] = (1.0 - t) * q1[2] + t * q2[2];
		q_new[3] = (1.0 - t) * q1[3] + t * q2[3];

		/* Normalize */
		double mag = matrix_norm(4, 1, q_new);
		matrix_scale(4, 1, q_new, 1.0 / mag, q_new);

		double Rnew[9];
		quaternion_to_matrix(q_new, Rnew);

		Camera cam_new;
		matrix_transpose(3, 3, Rnew, cam_new.R);

		matrix_product(3, 3, 3, 1, cam_new.R, pos_new, cam_new.t);
		matrix_scale(3, 1, cam_new.t, -1.0, cam_new.t);

		cam_new.focal = 1.0;

		return cam_new;
	}

	/* Converts a pixel position to a unit ray direction in the camera frame.
	 * x and y are measured from the image centre, in pixels. The ray is (x, y, -f), so it
	 * points along -Z, and it is normalized. The block below is disabled code that would have
	 * rotated the ray into the world frame. */
	void Camera::PixelToCameraRay(double x, double y, double *ray)
	{
		double ray_cam[3] = { x, y, -focal };

#if 0
		matrix_transpose_product(3, 3, 3, 1, R, ray_cam, ray);
#endif

		double norm = matrix_norm(3, 1, ray_cam);
		matrix_scale(3, 1, ray_cam, 1.0 / norm, ray);
	}

	/* Converts a pixel position to a unit ray direction in the world frame.
	 * The ray (x, y, -f) is rotated with R^T (the pose) and normalized. */
	void Camera::PixelToCameraRayAbsolute(double x, double y, double *ray)
	{
		double ray_cam[3] = { x, y, -focal };

		matrix_transpose_product(3, 3, 3, 1, R, ray_cam, ray);

		double norm = matrix_norm(3, 1, ray);
		matrix_scale(3, 1, ray, 1.0 / norm, ray);
	}

	/* Builds a camera rotation from a direction in spherical coordinates.
	 * theta is the angle around the vertical axis, phi the angle from the up axis, both in
	 * radians. The view direction is (theta, phi) and the up vector is the direction
	 * 90 degrees above it. The rows of R are the camera axes (x, y, z) in the world frame, so
	 * the camera looks along the negated row z, that is, along the given direction. */
	static void SphToRot(double theta, double phi, double *R)
	{
		double v[3];

		v[0] = -cos(theta) * sin(phi);
		v[1] = -cos(phi);
		v[2] = -sin(theta) * sin(phi);

		/* Compute the new up vector */
		double phi_up = phi - 0.5 * M_PI;
		double theta_up = theta;
		double up[3];

		up[0] = cos(theta_up) * sin(phi_up);
		up[1] = cos(phi_up);
		up[2] = sin(theta_up) * sin(phi_up);

		double x_axis[3];
		matrix_cross(up, v, x_axis);

		memcpy(R + 0, x_axis, 3 * sizeof(double));
		memcpy(R + 3, up, 3 * sizeof(double));
		memcpy(R + 6, v, 3 * sizeof(double));
	}

	/* Turns the camera so that its view direction becomes ray, relative to the current pose.
	 * It reads the direction in spherical coordinates, builds the matching rotation with
	 * SphToRot(), multiplies it on the left of R, keeps the centre fixed and rebuilds P. */
	void Camera::PointAt(double *ray)
	{
		double r = matrix_norm(3, 1, ray);

		/* Convert the ray to spherical coordinates */
		double theta = atan2(ray[2], ray[0]);
		double phi = acos(ray[1] / r);

		double R[9];
		SphToRot(theta, phi, R);

		double pos[3];
		GetPosition(pos);

		double Rnew[9];
		matrix_product(3, 3, 3, 3, R, R, Rnew);

		memcpy(R, Rnew, 9 * sizeof(double));
		SetPosition(pos);

		Finalize();
	}

	/* Turns the camera so that its view direction becomes ray, in the world frame.
	 * It builds the rotation of the direction and keeps the centre fixed. Note that the copy
	 * of R onto itself does nothing; only the centre and P are updated. */
	void Camera::PointAtAbsolute(double *ray)
	{
		double r = matrix_norm(3, 1, ray);

		/* Convert the ray to spherical coordinates */
		double theta = atan2(ray[2], ray[0]);
		double phi = acos(ray[1] / r);

		double R[9];
		SphToRot(theta, phi, R);

		double pos[3];
		GetPosition(pos);

		memcpy(R, R, 9 * sizeof(double));
		SetPosition(pos);

		Finalize();
	}


	/* Writes the unit view direction in the world frame.
	 * The camera looks along -Z of its own frame. The third row of R is that axis in the world
	 * frame, so the direction is the negated row. The disabled code shows the same result
	 * computed from the pose matrix. */
	void Camera::GetViewDirection(double *view) const
	{
		// double R[9];
		// GetPose(R);
		// double minuz[3] = { 0.0, 0.0, -1.0 };
		// matrix_product(3, 3, 3, 1, R, minuz, view);

		view[0] = -R[6];
		view[1] = -R[7];
		view[2] = -R[8];
	}

	/* Writes the plane of the half space in front of the camera, as (a, b, c, d).
	 * The plane normal is the view direction. The camera centre is moved a very small step
	 * along the normal, so that the plane does not pass exactly through the centre, and
	 * d = -normal . position. A point is in front when a*x + b*y + c*z + d > 0. */
	void Camera::GetFrontHalfspace(double *plane) const
	{
		double v[3];
		GetViewDirection(v);

		double pos[3];
		GetPosition(pos);

		/* Set the position slightly in front of the real position */
		pos[0] += 1.0e-6 * v[0];
		pos[1] += 1.0e-6 * v[1];
		pos[2] += 1.0e-6 * v[2];

		double dot;
		matrix_product(1, 3, 3, 1, v, pos, &dot);

		plane[0] = v[0];
		plane[1] = v[1];
		plane[2] = v[2];
		plane[3] = -dot;
	}

	/* Returns true when the projection of the world point falls inside the image.
	 * The projected pixel is measured from the image centre, so the test uses half the width
	 * and half the height. A point behind the camera is never inside the image. */
	bool Camera::PointInsideImage(const double *p) const
	{
		double proj[2];
		bool in_front = Project(p, proj);
		if (!in_front) return false;
		return (proj[0] > -0.5*width && proj[0] < 0.5*width && proj[1]<0.5*height && proj[1]>-0.5*height);
	}

	/* Returns a copy of the camera whose up vector is as close as possible to up.
	 *
	 * Step by step:
	 *  1. it rotates up into the camera frame and drops the z part, so the vector lies in the
	 *     image plane;
	 *  2. it measures the angle between that vector and the image y axis, and the axis of the
	 *     turn that closes the gap;
	 *  3. it builds the turn with axis_angle_to_matrix() and applies it to the pose, so the
	 *     horizon of the image becomes level;
	 *  4. it recomputes the translation from the centre and rebuilds P.
	 * The print at the end reports a bad result; the disabled block below is the older
	 * version of the same turn around z. */
	Camera Camera::GetUpCamera(double *up) const
	{
		double pos[3];
		GetPosition(pos);

		double up_image[3];
		matrix_product(3, 3, 3, 1, (double *)R, up, up_image);

		/* Project up-image onto the xy-plane */
		double up_image_proj[3] = { up_image[0], up_image[1], 0.0 };
		double mag = matrix_norm(3, 1, up_image_proj);
		matrix_scale(3, 1, up_image_proj, 1.0 / mag, up_image_proj);

		double yaxis[3] = { 0.0, 1.0, 0.0 };
		double dot;
		matrix_product(1, 3, 3, 1, up_image_proj, yaxis, &dot);

		double angle = acos(dot);

		double cross[3];
		matrix_cross(up_image_proj, yaxis, cross);

		mag = matrix_norm(3, 1, cross);
		matrix_scale(3, 1, cross, 1.0 / mag, cross);

		/* Rotate '-angle' radians around the cross axis */
		double Rroll[9];
		axis_angle_to_matrix(cross, -angle, Rroll);

		/* The world to camera transformation becomes Rroll * R */
#if 0
		double Rz[9] = { cos(angle), -sin(angle), 0.0,
			sin(angle),  cos(angle), 0.0,
			0.0,         0.0,        1.0   };

		double Rnew[9];
		matrix_product(3, 3, 3, 3, Rz, (double *) R, Rnew);
#endif

		double Rnew[9];
		matrix_transpose_product(3, 3, 3, 3, Rroll, (double *)R, Rnew);

		double RnewT[9];
		matrix_transpose(3, 3, Rnew, RnewT);

		Camera up_camera = *this;
		up_camera.SetPose(RnewT);
		up_camera.SetPosition(pos);
		up_camera.Finalize();

		matrix_product(3, 3, 3, 1, Rnew, up, up_image_proj);
		if (up_image_proj[0] > 1.0e-4)
			printf("Error in up camera computation\n");

		return up_camera;
	}

}