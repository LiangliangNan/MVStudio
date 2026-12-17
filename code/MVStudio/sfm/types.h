#ifndef SFM_TYPES_H
#define SFM_TYPES_H

/*
 * Basic data types shared by the SfM modules.
 */

#include <easy3d/core/types.h>

#include <utility>
#include <vector>


namespace sfm {

	/* One observation of a 3D point: the image index and the key index in that image. */
	typedef std::pair<int, int>		ImageKey;
	/* All observations of one 3D point, in no fixed order. */
	typedef std::vector<ImageKey>	ImageKeyVector;

	/*
	 * The views of one track: one feature seen in several images.
	 *
	 * A track starts as a chain of matches that link the same feature in several
	 * images, and becomes a 3D point when the images are registered.
	 */
	struct TrackData {
		ImageKeyVector	views;		// images and keys that see this point
		int				extra = -1;	// index of the 3D point, or -1 when the track has none
	};

	/*
	 * One 3D point of the reconstruction, with the views that see it.
	 *
	 * pos is in the world frame of the bundle: the first camera sits at the origin
	 * and looks along -Z. There is no unit; the scale comes from the first camera pair.
	 */
	struct PointData {
		easy3d::dvec3	pos;
		easy3d::ivec3	color;		// 0..255 per channel
		ImageKeyVector	views;
	};

}

#endif // SFM_TYPES_H
