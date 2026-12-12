
#ifndef _SFM_CAMERA_H_
#define _SFM_CAMERA_H_

#include <easy3d/core/types.h>



namespace sfm {

/*
 * The camera model of the library. It is a port of the Bundler model.
 *
 * Conventions that every function in this file follows:
 *  - A 3D point p is in the world frame. The camera frame point is q = R * p + t.
 *  - R is a 3x3 rotation in row-major order. It turns a world point into a camera point.
 *  - The camera looks along -Z of its own frame.
 *  - The image projection uses the bundle frame: x to the right, y up, z towards the viewer.
 *    The pixel coordinates are u = f * X / (-Z) + cx and v = f * Y / (-Z) + cy.
 *  - The image origin is the image centre in the lower level calls of Bundler, so cx and cy
 *    are zero in the 3x3 intrinsic matrix. Callers add half the image size when they need
 *    coordinates that start at the top left pixel.
 *  - A camera centre is C = -R^T * t.
 *
 * Units: focal length in pixels, angles in radians, 3D points in the unit of the
 * reconstruction (it is not metric), image sizes in pixels.
 */

/* Number of parameters of one camera in the bundle adjuster: 3 for the translation,
 * 3 for the rotation update, 1 for the focal length and 2 for the radial distortion. */
#define NUM_CAMERA_PARAMS 9

/* Degree of the polynomial that inverts the radial distortion. It has 6 coefficients,
 * which is enough for the strong distortion of wide angle lenses. */
#define POLY_INVERSE_DEGREE 6

	/* One camera, as the bundle adjuster sees it.
	 *
	 * A camera turns a world point p into the camera point q = R * p + t. The camera looks
	 * along -Z, so a point is in front of the camera when q.z < 0. The projection of q is
	 * u = f * q.x / (-q.z), v = f * q.y / (-q.z), and the radial distortion is applied to
	 * these normalized coordinates before the focal length multiplies them.
	 *
	 * All members start at zero. The bundle adjuster reads the constraint arrays, so they
	 * must never hold values that nobody set. */
	struct camera_params_t {
		double R[9] = { 0 };     /* Rotation, world to camera, row-major. */
		double t[3] = { 0 };     /* Translation, in world units: q = R * p + t. */
		double f = 0;            /* Focal length in pixels. */
		double k[2] = { 0 };     /* Radial distortion: the factor is 1 + k0*r^2 + k1*r^4,
								 * where r is the distance to the image centre divided by f. */
		double k_inv[POLY_INVERSE_DEGREE] = { 0 }; /* Coefficients of the polynomial that undoes k.
								 * It is fitted by invert_distortion(). */
		char constrained[NUM_CAMERA_PARAMS] = { 0 }; /* 1 when the parameter is held near its
								 * constraint. Indices 0-5 are the camera centre, 6 the focal
								 * length and 7-8 the two distortion terms. */
		double constraints[NUM_CAMERA_PARAMS] = { 0 };  /* Target value of each constrained parameter. */
		double weights[NUM_CAMERA_PARAMS] = { 0 };      /* Weight of each constrained parameter. Zero
								 * means that the parameter is free. */
		double K_known[9] = { 0 };  /* Intrinsics given by the user, row-major 3x3. Used only when
								 * known_intrinsics is set. */
		double k_known[5] = { 0 };  /* Distortion terms of the known intrinsics (fisheye model). */

		char known_intrinsics = 0;   /* 1 when K_known holds the intrinsics of the camera. */

		double f_scale = 1.0;    /* Scale that the bundle adjuster applies to the focal length
								 * before it optimizes it. It keeps the numbers near one. */
		double k_scale = 1.0;    /* The same scale for the distortion terms. */
	};


	/* Writes the 3x3 intrinsic matrix K in row-major order.
	 * K holds the focal length on its diagonal and zeros elsewhere (the principal point is the
	 * image centre). When the camera has known intrinsics, K_known is copied instead. */
	void	 get_intrinsics(const camera_params_t &camera, double *K);

	/* Returns the distance between the centres of two cameras, in world units.
	 * Note: it reads the centre directly from t, which is how the bundle file stores it. */
	double camera_distance(const camera_params_t* cam1, const camera_params_t* cam2);

	/* Compute the angle between two rays, in radians.
	 * p and q are pixel coordinates in the first and the second image. The function turns each
	 * pixel into a direction in the world frame and returns the angle between the two
	 * directions. A small angle means that the point is far away and is badly conditioned. */
	double compute_ray_angle(easy3d::dvec2 p, easy3d::dvec2 q, const camera_params_t &cam1, const camera_params_t &cam2);

	/* Check cheirality for a camera and a point: true when the point lies in front of the
	 * camera. It assumes that t holds the camera centre (the bundle file convention), so it
	 * subtracts t before the rotation, unlike Camera::PointInFront(). */
	bool	 check_cheirality(easy3d::dvec3 p, const camera_params_t &camera);

	/* Undoes the radial distortion of one normalized image point.
	 * p is (x/f, y/f) of a distorted pixel. The result is the point of the pinhole model that
	 * projects to the same pixel. It uses the fitted polynomial k_inv. */
	easy3d::dvec2	 undistort_normalized_point(easy3d::dvec2 p, camera_params_t c);

	/* Fits a polynomial that inverts a radial distortion model.
	 * n_in is the number of terms of the forward model k_in, n_out the number of terms of the
	 * inverse k_out. The fit samples the radius from r0 to r1 and solves the least squares
	 * problem with dgelsy. The inverse cannot be written in closed form, so it is fitted. */
	void   invert_distortion(int n_in, int n_out, double r0, double r1,
		double *k_in, double *k_out);






	/* The camera of one image in the reconstruction.
	 *
	 * It is the same model as camera_params_t, with more helpers for geometry: the projection
	 * matrix P, the pose as a quaternion, the view direction and the half spaces. R turns a
	 * world point into a camera point (q = R * p + t), and the camera looks along -Z. */
	class Camera {
	public:
		/* Makes a free camera at the origin: no pose, no focal length, no constraint. */
		Camera() {
			adjusted = false;

			constrained[0] = constrained[1] = constrained[2] = false;
			constrained[3] = constrained[4] = constrained[5] = false;
			constrained[6] = false;

			constraints[0] = constraints[1] = constraints[2] = 0.0;
			constraints[3] = constraints[4] = constraints[5] = 0.0;
			constraints[6] = 0.0;

			constraint_weights[0] = constraint_weights[1] = constraint_weights[2] = 0.0;
			constraint_weights[3] = constraint_weights[4] = constraint_weights[5] = 0.0;
			constraint_weights[6] = 0.0;

			k[0] = k[1] = 0.0;
		}

		/* Builds the projection matrix P = K * [R|t] from the current focal length and pose.
		 * Call it after any change of R, t or focal. */
		void Finalize();
		/* Get rigid transform for this camera: the 3x4 matrix [R|t], row-major. */
		void GetRigid(double *T) const;
		/* Get a 4x4 rigid transform: [R|t] in the first three rows and (0,0,0,1) in the last. */
		void GetRigid4x4(double *T) const;
		/* Return the position of the camera centre in the world frame: C = -R^T * t. */
		void inline GetPosition(double *pos) const {
			pos[0] = R[0] * t[0] + R[3] * t[1] + R[6] * t[2];
			pos[1] = R[1] * t[0] + R[4] * t[1] + R[7] * t[2];
			pos[2] = R[2] * t[0] + R[5] * t[1] + R[8] * t[2];

			pos[0] = -pos[0];
			pos[1] = -pos[1];
			pos[2] = -pos[2];
		}

		/* Puts the camera centre at pos (world frame) and keeps the rotation.
		 * It writes t = -R * pos. */
		void SetPosition(const double *pos);
		/* Return the pose of the camera as a rotation matrix, camera to world (R^T). */
		void GetPose(double *R) const;
		/* Return the pose as a quaternion (x, y, z, w), camera to world. */
		void GetPoseQuaternion(double *q) const;
		/* Set the pose from a rotation matrix, camera to world. It stores the transpose as R. */
		void SetPose(const double *R);
		/* Rolls the camera about its view axis by rotate quarter turns (90 degrees each).
		 * Used to keep the images upright. */
		void GetUprightRotation(int rotate, double *R);
		/* Return the 3x3 intrinsic matrix K: focal length on the diagonal, else zero. */
		void GetIntrinsics(double *K) const;
		/* Horizontal field of view in radians: 2 * atan(width / (2f)). */
		double GetFOV() const;
		/* The larger field of view after rotate quarter turns. A printing call in the
		 * second branch shows both fields of view during debugging. */
		double GetFOVMax(int rotate) const;
		/* Sets the focal length so that the horizontal field of view is fov degrees. */
		void SetFOV(double fov);
		/* Projects a world point into the image (pixel, origin at the image centre) and
		 * applies the radial distortion. Returns true when the point is in front of the camera
		 * (q.z < 0). When the distortion is not valid, it returns the point without it. */
		bool Project(const double *p, double *proj) const;
		/* Computes the essential matrix E and the fundamental matrix F between this camera
		 * and cam. The first camera is moved to the canonical pose before the computation. */
		void ComputeEssentialMatrix(const Camera &cam, double *E, double *F);
		/* Flips the camera over the z-axis and rebuilds P. Older bundle files use the other
		 * sign of z. */
		void Reflect();
		/* Compute the distance to another camera centre. */
		double CameraDistance(const Camera &cam) const;
		/* Returns true if the given world point is in front of the camera (q.z < 0). */
		bool PointInFront(double *p);
		/* Returns true if the given 2D point is above the horizon line of the camera.
		 * The horizon line is set by the code that uses the camera constraints. */
		bool PointAboveHorizon(double *p);

		/* Convert a pixel position to a unit ray direction in the camera frame.
		 * x and y are measured from the image centre, in pixels. The ray points along -Z. */
		void PixelToCameraRay(double x, double y, double *ray);
		/* Convert a pixel position to a unit ray direction in the world frame. */
		void PixelToCameraRayAbsolute(double x, double y, double *ray);
		/* Turn the camera so that its view direction is ray, relative to the current pose. */
		void PointAt(double *ray);
		/* Turn the camera so that its view direction is ray, in the world frame. */
		void PointAtAbsolute(double *ray);
		/* Return the unit view direction in the world frame: the third row of R, negated. */
		void GetViewDirection(double *view) const;
		/* Return the plane of the half space in front of the camera, as (a, b, c, d) with
		 * a*x + b*y + c*z + d > 0 for the points in front. */
		void GetFrontHalfspace(double *plane) const;
		/* Returns true when the projection of the world point falls inside the image. */
		bool PointInsideImage(const double *p) const;

		/* Get a copy of the camera whose up vector is as close as possible to up (a direction
		 * in the world frame), so that the horizon of the image is level. */
		Camera GetUpCamera(double *up) const;

		bool		adjusted;		/* Has this camera been adjusted? It is false for an image that the
								 * reconstruction could not place. */
		double	focal;		/* Focal length, in pixels. */
		double	k[2];			/* Radial distortion: factor 1 + k0*r^2 + k1*r^4. */
		double	R[9], t[3];		/* Extrinsics: q = R * p + t. R is row-major, world to camera. */
		double	Pmatrix[12];	/* Projection matrix P = K * [R|t], row-major 3x4. Set by Finalize(). */
		int		width, height;	/* Image dimensions, in pixels. */

		/* Horizon line, as (a, b, c): a*x + b*y + c > 0 is above the horizon. */
		double m_horizon[3];

		/* Constraints on the camera centre and the intrinsics. Indices 0-2 are the centre,
		 * 3-5 are unused, 6 is the focal length. */
		bool		constrained[7];
		double	constraints[7];
		double	constraint_weights[7];

	};

	/* Interpolate between two camera views: t = 0 gives cam1 and t = 1 gives cam2.
	 * The centre moves on a straight line and the rotation is mixed as a quaternion, so the
	 * result turns smoothly. The definition is named InterpolateCameras() in camera.cpp. */
	Camera interpolate_cameras(const Camera &cam1, const Camera &cam2, double t);


}


#endif /* __camera_h__ */
