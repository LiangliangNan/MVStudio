#include "geometry.h"


namespace sfm {

	/*
	 * Writes the 3D position of a point: three numbers on one line.
	 * The format is the one that other tools of this project read for a point
	 * list: "x y z" separated by spaces.
	 */
	/*Write the Coordinates*/
	void PointData::write(FILE *f)
	{
		fprintf(f, "%lf %lf %lf\n", pos[0], pos[1], pos[2]);
	}


	/*
	 * Reads one track from a text stream.
	 *
	 * Layout: an integer with the number of views, then that many pairs of
	 * integers "image key". The reads use fscanf, so any amount of white space
	 * between the numbers is allowed, and a new line is not needed.
	 *
	 * The function appends to views; it does not clear the list. It does not check
	 * the return value of fscanf, so a truncated file gives a wrong count.
	 */
	/* Read/write routines for tracks */
	void TrackData::read(FILE *f)
	{
		int size;
		fscanf(f, "%d", &size);

		for (int i = 0; i < size; i++) {
			ImageKey ik;
			fscanf(f, "%d %d", &(ik.first), &(ik.second));
			views.push_back(ik);
		}
	}

	/*
	 * Writes one track to a text stream.
	 *
	 * Layout: the number of views, then " image key" for every view, then a new
	 * line. The format is the one that TrackData::read() expects.
	 */
	void TrackData::write(FILE *f)
	{
		int size = (int)views.size();
		fprintf(f, "%d", size);

		for (int i = 0; i < size; i++) {
			fprintf(f, " %d %d", views[i].first, views[i].second);
		}

		fprintf(f, "\n");
	}

}
