/* Compute relationships between images */

#ifndef _SFM_REGISTER_H_
#define _SFM_REGISTER_H_

#include "keys.h"
#include <vector>


namespace sfm {

	/*
	 * The kind of 2D motion between two images.
	 *
	 * MotionRigid: a 2D similarity (rotation, scale and shift). It fits a pair that
	 * looks at a flat scene from the same direction; the 3D shape is not known from
	 * it, but the model tells whether the pair can be used at all.
	 *
	 * MotionHomography: a full 3x3 projective map of a plane. It fits a flat scene
	 * from different directions.
	 */
	enum MotionModel {
		MotionRigid,
		MotionHomography
	};

	/*
	 * Estimate a transform between two sets of key points.
	 *
	 * The function runs RANSAC over the matches. One trial takes the minimum
	 * number of matches (3 for MotionRigid, 4 for MotionHomography), solves the
	 * model on them, and counts the matches that agree with the model (a
	 * reprojection distance under RANSACthresh pixels). The best model is refitted
	 * on all its inliers with a least-squares step.
	 *
	 * k1, k2: keys of the two images, in the coordinate system of the caller.
	 * matches: candidate matches; the indices address k1 and k2.
	 * mm: the motion model, see MotionModel.
	 * nRANSAC: number of random trials.
	 * RANSACthresh: inlier distance in pixels.
	 * Mout: output, 3 x 3 row-major. It is written even when no model is found.
	 *
	 * Returns the indices (into matches) of the inliers of the best model. The
	 * list is empty when there are fewer matches than the minimum, and the
	 * function then also prints an error.
	 */
	std::vector<int> estimate_transform(
		const std::vector<Keypoint> &k1,
		const std::vector<Keypoint> &k2,
		const std::vector<KeypointMatch> &matches,
		MotionModel mm,
		int nRANSAC, double RANSACthresh,
		double *Mout
		);

}

#endif /* _SFM_REGISTER_H_ */
