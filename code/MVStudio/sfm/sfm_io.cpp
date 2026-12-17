#include "sfm.h"

#include <easy3d/core/point_cloud.h>
#include <easy3d/util/file_system.h>
#include <easy3d/util/logging.h>
namespace file_system = easy3d::file_system;

#include "../../3rd_party/mvglib/matrix_driver.h"

#include <cfloat>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>


namespace sfm {

	void SfM::load_image_names() {
		LOG(DETAIL) << "list file: " << option_.list_file << std::endl;

		/* The C reader is used because the C++ stream reader could read only short
		 * paths on macOS. */
		FILE *input = fopen(option_.list_file.c_str(), "r");
		if (NULL == input) {
			std::cerr << "could not open list file" << std::endl;
			return;
		}

		image_data_.clear();

#ifndef LINE_MAX
#  define LINE_MAX 2048
#endif
		char line[LINE_MAX];

		while (!feof(input)) {
			if (fgets(line, LINE_MAX, input) == NULL)
				break;

			std::istringstream stream(line);
			if (stream.fail())
				break;

			std::string image_file, dummy;
			int img_width, img_height;
			float focal_length;
			stream >> image_file >> dummy >> img_width >> dummy >> img_height >> dummy >> focal_length;

			if (stream.fail())
				break;

			if (!file_system::is_file(image_file)) {
				LOG(WARNING) << "image file '" << file_system::simple_name(image_file) << "' doesn't exist" << std::endl;
				continue;
			}

			std::string key_file = option_.key_directory + "/" + file_system::base_name(image_file) + ".key";
			if (!file_system::is_file(key_file)) {
				LOG(WARNING) << "key file '" << file_system::simple_name(key_file) << "' doesn't exist" << std::endl;
				continue;
			}

			ImageData data;
			data.image_file = image_file;
			data.key_file = key_file;
			data.init_focal = focal_length;
			image_data_.push_back(data);
		}
		fclose(input);

		// Create the match table now that the number of images is known.
		match_table_ = MatchTable(num_of_images());
	}


	void SfM::load_match_table() {
		std::ifstream input(option_.match_table_file.c_str());
		if (input.fail()) {
			LOG(WARNING) << "could not open match table file '" << option_.match_table_file << "'" << std::endl;
			return;
		}

		remove_all_matches();

		while (!input.eof()) {
			int img1, img2, num;
			input >> img1 >> img2 >> num;
			if (input.fail())
				break;

			// The pair exists even when the list below is empty.
			set_match(img1, img2);

			std::vector<KeypointMatch> matches;
			for (int i = 0; i < num; ++i) {
				int k1, k2;
				input >> k1 >> k2;
				if (input.fail())
					break;
				matches.push_back(KeypointMatch(k1, k2));
			}

			MatchIndex idx(img1, img2);
			match_table_.match_list(idx) = matches;
		}
	}


	void SfM::load_keys() {
		const int num_images = num_of_images();
		for (int i = 0; i < num_images; i++)
			image_data_[i].load_keys();
	}


	void SfM::read_camera_constraints(const std::string& file) {
		std::ifstream input(file.c_str());
		if (input.fail()) {
			LOG(WARNING) << "could not open file '" << file << "'" << std::endl;
			return;
		}

		std::string line;
		while (!input.eof()) {
			getline(input, line);
			if (input.fail() || line.empty())
				continue;

			if (line[0] == ' ' || line[0] == '%' || line[0] == '#')
				continue;  /* comment or whitespace */

			std::istringstream string_stream(line);
			int cam_idx;
			double x, y, z, xw, yw, zw;
			string_stream >> cam_idx >> x >> y >> z >> xw >> yw >> zw;
			if (string_stream.fail() || cam_idx < 0 || cam_idx >= num_of_images())
				continue;

			ImageData &image = image_data_[cam_idx];
			if (x != -999.0) {
				image.camera_constrained[0] = true;
				image.camera_constraints[0] = xw;
			}
			if (y != -999.0) {
				image.camera_constrained[1] = true;
				image.camera_constraints[1] = yw;
			}
			if (z != -999.0) {
				image.camera_constrained[2] = true;
				image.camera_constraints[2] = zw;
			}
		}
	}


	void SfM::dump_output_file(const std::string& filename,
		int num_cameras, int num_points,
		const std::vector<int>& added_order,
		const std::vector<camera_params_t>& cameras,
		const std::vector<easy3d::dvec3>& points,
		const std::vector<easy3d::ivec3>& colors,
		const std::vector<ImageKeyVector>& pt_views)
	{
		const int num_images = num_of_images();

		// Count the points that at least one camera sees.
		int num_visible_points = 0;
		for (int i = 0; i < num_points; i++) {
			if (!pt_views[i].empty())
				num_visible_points++;
		}
		if (num_visible_points == 0)
			return;

		std::ofstream output(filename.c_str());
		if (output.fail()) {
			LOG(WARNING) << "could not create file '" << filename << "'" << std::endl;
			return;
		}

		/* Print version number */
		output << "# Bundle file v0.3" << std::endl;
		output << num_images << " " << num_visible_points << std::endl;

		/* Dump cameras */
		for (int i = 0; i < num_images; i++) {
			// Find the camera of image i. idx stays -1 when the image was not
			// registered; such an image gets an empty camera block.
			int idx = -1;
			for (int j = 0; j < num_cameras; j++) {
				if (added_order[j] == i) {
					idx = j;
					break;
				}
			}

			if (idx == -1) {
				output << "0 0 0" << std::endl;
				output << "0 0 0\n0 0 0\n0 0 0\n0 0 0\n";
			}
			else {
				output << cameras[idx].f << " " << cameras[idx].k[0] << " " << cameras[idx].k[1] << std::endl
					<< cameras[idx].R[0] << " " << cameras[idx].R[1] << " " << cameras[idx].R[2] << std::endl
					<< cameras[idx].R[3] << " " << cameras[idx].R[4] << " " << cameras[idx].R[5] << std::endl
					<< cameras[idx].R[6] << " " << cameras[idx].R[7] << " " << cameras[idx].R[8] << std::endl;

				// The solver keeps the camera centre in t, so the bundle file gets the
				// translation of the projection: x_cam = R * X + t with t = -R * centre.
				double t[3];
				matrix_product(3, 3, 3, 1, cameras[idx].R, cameras[idx].t, t);
				matrix_scale(3, 1, t, -1.0, t);
				output << t[0] << " " << t[1] << " " << t[2] << std::endl;
			}
		}

		/* Dump points. The colour holds values in 0..255. */
		for (int i = 0; i < num_points; i++) {
			const int num_visible = (int)pt_views[i].size();
			if (num_visible == 0)
				continue;

			/* Position */
			output << points[i].x << " " << points[i].y << " " << points[i].z << std::endl;
			/* Color */
			output << colors[i].x << " " << colors[i].y << " " << colors[i].z << std::endl;

			// One entry per view: image index, key index, and the position of the
			// key in image coordinates (centred on the image, y up).
			output << num_visible << " ";
			for (int j = 0; j < num_visible; j++) {
				// pt_views stores a camera index; the file wants an image index.
				const int img = added_order[pt_views[i][j].first];
				const int key = pt_views[i][j].second;

				const double x = image_data_[img].keys[key].x;
				const double y = image_data_[img].keys[key].y;
				output << img << " " << key << " " << x << " " << y << " ";
			}
			output << std::endl;
		}
	}


	void SfM::dump_sparse_points_ply(const std::string& filename,
		int num_points, const std::vector<easy3d::dvec3>& points,
		const std::vector<easy3d::ivec3>& colors,
		const std::vector<ImageKeyVector>& pt_views)
	{
		int num_visible_points = 0;
		for (int i = 0; i < num_points; i++) {
			if (!pt_views[i].empty())
				num_visible_points++;
		}

		std::ofstream output(filename.c_str());
		if (output.fail()) {
			LOG(WARNING) << "could not create file '" << filename << "'" << std::endl;
			return;
		}

		output << "ply" << std::endl
			<< "format ascii 1.0" << std::endl
			<< "element vertex " << num_visible_points << std::endl
			<< "property float x" << std::endl
			<< "property float y" << std::endl
			<< "property float z" << std::endl
			<< "property uchar red" << std::endl
			<< "property uchar green" << std::endl
			<< "property uchar blue" << std::endl
			<< "end_header" << std::endl;

		for (int i = 0; i < num_points; i++) {
			if (pt_views[i].empty())
				continue;
			output << points[i].x << " " << points[i].y << " " << points[i].z << " "
				<< std::lround(colors[i].x) << " "
				<< std::lround(colors[i].y) << " "
				<< std::lround(colors[i].z) << std::endl;
		}
	}


	void SfM::fill_point_cloud(easy3d::PointCloud* pset,
		int num_points, const std::vector<easy3d::dvec3>& points,
		const std::vector<easy3d::ivec3>& colors,
		const std::vector<ImageKeyVector>& pt_views)
	{
		if (!pset)
			return;

		int num_visible = 0;
		for (int i = 0; i < num_points; ++i) {
			if (!pt_views[i].empty())
				++num_visible;
		}

		pset->clear();
		pset->resize(num_visible);
		std::vector<easy3d::vec3>& pts = pset->points();
		auto cls = pset->vertex_property<easy3d::vec3>("v:color");

		int k = 0;
		for (int i = 0; i < num_points; ++i) {
			if (pt_views[i].empty())
				continue;
			pts[k] = easy3d::vec3(points[i].x, points[i].y, points[i].z);
			cls[easy3d::PointCloud::Vertex(k)] = easy3d::vec3(
				colors[i].x / 255.0f, colors[i].y / 255.0f, colors[i].z / 255.0f);
			++k;
		}
	}

}
