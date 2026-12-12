
/* Geometric primitives */

#ifndef _SFM_GEOMETRY_H_
#define _SFM_GEOMETRY_H_

#include <easy3d/core/types.h>

#include <vector>


namespace sfm {


	/*
	 * One observation of a 3D point: the image and the key index in that image.
	 * first is the image index, second is the key index in the key list of the image.
	 */
	typedef std::pair<int, int>		ImageKey;
	/* All observations of one 3D point, in no fixed order. */
	typedef std::vector<ImageKey>	ImageKeyVector;

	/*
	 * The views of one track, that is, of one 3D point.
	 *
	 * A track starts as a chain of matches that link the same feature in several
	 * images, and becomes a 3D point when the images are registered.
	 *
	 * The text format of read() and write() is: "count" then "image key" pairs,
	 * all separated by spaces, and a new line at the end.
	 */
	class TrackData {
	public:
		// Creates an empty track.
		TrackData() : extra(-1) {}
		// Creates a track with the given views.
		TrackData(ImageKeyVector vs) : views(vs), extra(-1) { }

		/* Read/write routines */
		// Reads one track from a text stream; appends the views to views, it does not
		// clear the list first.
		void read(FILE *f);
		// Writes one track to a text stream: count, then the (image, key) pairs.
		void write(FILE *f);

		ImageKeyVector	views;   // images and keys that see this point
		int				extra;   // free slot for the caller; -1 means unused
	};


	/* Data for 3D points */
	/*
	 * One 3D point of the reconstruction, with the views that see it.
	 *
	 * pos is the position in the world frame. The frame is the one of the first
	 * camera of the bundle: the first camera sits at the origin and looks along -Z.
	 * There is no unit; the scale comes from the first camera pair.
	 */
	class PointData {
	public:
		// Creates a point at the origin with no views and not fixed.
		PointData() { fixed = false; }

		/* Write coordinates*/
		// Writes "x y z" on one line, in the units of the world frame.
		void write(FILE *f);

		easy3d::dvec3	pos;	/* 3D position of the point */
		easy3d::dvec3	norm;	/* Estimated normal for this point */
		easy3d::ivec3	color;	/* Color of the point, 0..255 per channel */
		double	conf;	/* Confidence in this point */

		ImageKeyVector	views;	/* View / keys corresponding to this point */
		bool	fixed;			/* Should this point be fixed during bundle adjustment? */

		float*	desc;			/* Descriptor for this point */
		int		num_vis;		/*number of images that see this point*/
		int		ref_image;		/* Reference image */
	};

}

#endif /* _SFM_GEOMETRY_H_ */
