#ifndef SFM_SFM_UTIL_H
#define SFM_SFM_UTIL_H

/*
 * Bundle file and PMVS helpers used outside the SfM pipeline.
 */

#include "camera.h"

#include <string>
#include <vector>


namespace sfm {

	/* One view of a 3D point: the image, the key in that image and the pixel
	 * position of the key (origin at the image centre, y up). */
	struct view_t {
		int image = 0;
		int key = 0;
		double x = 0.0;
		double y = 0.0;
	};

	/* One 3D point of a bundle file: position, color in 0..255 and its views. */
	struct point_t {
		double pos[3] = { 0.0, 0.0, 0.0 };
		double color[3] = { 0.0, 0.0, 0.0 };
		std::vector<view_t> views;
	};


	/* Read a bundle file (v0.3, or an older version). Cameras with f = 0 are
	 * kept in the list. Points without views are skipped. */
	void read_bundle_file(const std::string& bundle_file,
		std::vector<camera_params_t>& cameras,
		std::vector<point_t>& points);

	/* Write a bundle file in v0.3 format. Cameras with f = 0 are skipped and
	 * the view image indices are remapped to the written cameras. */
	void write_bundle_file(const std::string& bundle_file,
		const std::vector<camera_params_t>& cameras,
		const std::vector<point_t>& points);

	/* Read one image path per line. Empty lines are skipped. */
	void read_list_file(const std::string& list_file, std::vector<std::string>& files);

	/* Write the inputs of PMVS: one txt file per registered camera with its
	 * projection matrix, and the PMVS options file. 'half_resolution' sets the
	 * working resolution: PMVS then reconstructs at half the image resolution,
	 * which is about four times faster. */
	void write_pmvs(const std::string& txt_path,
		const std::string& pmvs_option_file,
		const std::vector<std::string>& images,
		const std::vector<camera_params_t>& cameras,
		bool half_resolution);

	/* Write the visibility file of PMVS: for each camera, the cameras that
	 * share at least 32 points with it. */
	void write_vis_file(const std::string& vis_file,
		const std::vector<camera_params_t>& cameras,
		const std::vector<point_t>& points);

	/* Remove the radial distortion of one image and save the result. */
	void undistort_image(const std::string& in_file,
		const camera_params_t& camera,
		const std::string& out_file);

}


#endif // SFM_SFM_UTIL_H
