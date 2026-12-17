#include "sfm_util.h"
#include "features.h"

#include <easy3d/util/logging.h>
#include <easy3d/util/file_system.h>
#include <easy3d/fileio/image_io.h>
#include <3rd_party/stb/stb_image.h>

#include "../../3rd_party/mvglib/matrix_driver.h"

#include <cmath>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <thread>

using easy3d::ImageIO;
namespace file_system = easy3d::file_system;


namespace sfm {

	void read_bundle_file(const std::string& bundle_file,
		std::vector<camera_params_t>& cameras,
		std::vector<point_t>& points)
	{
		std::ifstream input(bundle_file.c_str());
		if (input.fail()) {
			std::cerr << "could not open file: '" << bundle_file << "'" << std::endl;
			return;
		}

		int num_images = 0, num_points = 0;
		double bundle_version = 0.3;

		std::string first_line;
		getline(input, first_line);
		std::istringstream line_stream(first_line);
		if (!first_line.empty() && first_line[0] == '#') {
			std::string dummy;
			char v;
			line_stream >> dummy >> dummy >> dummy >> v >> bundle_version;
			input >> num_images >> num_points;
		}
		else if (!first_line.empty() && first_line[0] == 'v') {
			char v;
			line_stream >> v >> bundle_version;
			input >> num_images >> num_points;
		}
		else {
			bundle_version = 0.1;
			input >> num_images >> num_points;
		}

		std::cout << "[ReadBundleFile] Reading " << num_images << " images and "
			<< num_points << " points" << std::endl;

		/* Read cameras */
		for (int i = 0; i < num_images; i++) {
			double focal_length = 0.0, k0 = 0.0, k1 = 0.0;
			double R[9] = { 0 };
			double t[3] = { 0 };

			input >> focal_length >> k0 >> k1;
			input >> R[0] >> R[1] >> R[2] >> R[3] >> R[4] >> R[5] >> R[6] >> R[7] >> R[8];
			input >> t[0] >> t[1] >> t[2];

			/* Flip the scene for the old bundle format. */
			if (bundle_version < 0.3) {
				R[2] = -R[2];
				R[5] = -R[5];
				R[6] = -R[6];
				R[7] = -R[7];
				t[2] = -t[2];
			}

			camera_params_t cam;
			cam.f = focal_length;
			cam.k[0] = k0;
			cam.k[1] = k1;
			memcpy(cam.R, R, sizeof(double) * 9);
			memcpy(cam.t, t, sizeof(double) * 3);

			cameras.push_back(cam);
		}

		/* Read points */
		int total_num_visible = 0;
		for (int i = 0; i < num_points; i++) {
			point_t pt;

			input >> pt.pos[0] >> pt.pos[1] >> pt.pos[2];
			input >> pt.color[0] >> pt.color[1] >> pt.color[2];

			int num_visible = 0;
			input >> num_visible;
			total_num_visible += num_visible;

			for (int j = 0; j < num_visible; j++) {
				view_t view;
				input >> view.image >> view.key;

				if (bundle_version >= 0.3)
					input >> view.x >> view.y;

				pt.views.push_back(view);
			}

			if (bundle_version < 0.3)
				pt.pos[2] = -pt.pos[2];

			if (num_visible > 0)
				points.push_back(pt);
		}

		std::cout << "Num visible: " << total_num_visible << std::endl;
	}


	void write_bundle_file(const std::string& bundle_file,
		const std::vector<camera_params_t>& cameras,
		const std::vector<point_t>& points)
	{
		std::ofstream output(bundle_file.c_str());
		if (output.fail()) {
			std::cerr << "could not open file: '" << bundle_file << "'" << std::endl;
			return;
		}

		const int num_images = (int)cameras.size();
		const int num_points = (int)points.size();

		/* Count the cameras with a focal length and map each camera index to
		 * its index in the written list. */
		int num_good_images = 0;
		std::vector<int> map(num_images, -1);
		for (int i = 0; i < num_images; i++) {
			if (cameras[i].f == 0)
				continue;

			map[i] = num_good_images;
			num_good_images++;
		}

		std::cout << "[WriteBundleFile] Writing " << num_good_images << " images and "
			<< num_points << " points..." << std::endl;

		output << "# Bundle file v0.3" << std::endl;
		output << num_good_images << " " << num_points << std::endl;

		/* Write cameras */
		for (int i = 0; i < num_images; i++) {
			if (cameras[i].f == 0)
				continue;

			output << cameras[i].f << " 0.0 0.0" << std::endl;

			const double *R = cameras[i].R;
			output << R[0] << " " << R[1] << " " << R[2] << " "
				<< R[3] << " " << R[4] << " " << R[5] << " "
				<< R[6] << " " << R[7] << " " << R[8] << std::endl;

			const double *t = cameras[i].t;
			output << t[0] << " " << t[1] << " " << t[2] << std::endl;
		}

		/* Write points */
		for (int i = 0; i < num_points; i++) {
			const double *pos = points[i].pos;
			output << pos[0] << " " << pos[1] << " " << pos[2] << std::endl;

			const double *color = points[i].color;
			output << static_cast<int>(std::lround(color[0])) << " "
				<< static_cast<int>(std::lround(color[1])) << " "
				<< static_cast<int>(std::lround(color[2])) << std::endl;

			const int num_visible = (int)points[i].views.size();
			output << num_visible << " ";

			for (int j = 0; j < num_visible; j++) {
				const int view = map[points[i].views[j].image];
				const int key = points[i].views[j].key;
				const double x = points[i].views[j].x;
				const double y = points[i].views[j].y;

				output << view << " " << key << " " << x << " " << y << " ";
			}

			output << std::endl;
		}
	}


	void read_list_file(const std::string& list_file, std::vector<std::string>& files)
	{
		std::ifstream input(list_file.c_str());
		if (input.fail()) {
			std::cerr << "could not open file: '" << list_file << "'" << std::endl;
			return;
		}

		std::string line;
		while (getline(input, line)) {
			std::istringstream line_stream(line);
			std::string file;
			line_stream >> file;
			if (!line_stream.fail())
				files.push_back(file);
		}
	}


	void write_pmvs(const std::string& txt_path,
		const std::string& pmvs_option_file,
		const std::vector<std::string>& images,
		const std::vector<camera_params_t>& cameras,
		bool half_resolution)
	{
		const int num_cameras = (int)cameras.size();
		int count = 0;

		for (int i = 0; i < num_cameras; i++) {
			if (cameras[i].f == 0.0)
				continue;

			std::ostringstream string_stream;
			string_stream << txt_path << "/" << std::setfill('0') << std::setw(4) << count << ".txt";
			const std::string txt_file = string_stream.str();

			std::ofstream output(txt_file.c_str());
			if (output.fail()) {
				std::cerr << "could not open file: '" << txt_file << "'" << std::endl;
				return;
			}

			const double focal = cameras[i].f;
			const double *R = cameras[i].R;
			const double *t = cameras[i].t;

			int w = 0;
			int h = 0;
			stbi_info(images[i].c_str(), &w, &h, nullptr);

			const double K[9] =
			{ -focal, 0.0, 0.5 * w - 0.5,
			0.0, focal, 0.5 * h - 0.5,
			0.0, 0.0, 1.0 };

			const double Ptmp[12] =
			{ R[0], R[1], R[2], t[0],
			R[3], R[4], R[5], t[1],
			R[6], R[7], R[8], t[2] };

			double P[12];
			matrix_product(3, 3, 3, 4, K, Ptmp, P);
			matrix_scale(3, 4, P, -1.0, P);

			output << "CONTOUR" << std::endl;
			output << P[0] << " " << P[1] << " " << P[2] << " " << P[3] << std::endl;
			output << P[4] << " " << P[5] << " " << P[6] << " " << P[7] << std::endl;
			output << P[8] << " " << P[9] << " " << P[10] << " " << P[11] << std::endl;
			count++;
		}

		/* Write the options file. Level 0 works at the image resolution, level 1
		 * at half of it. */
		std::ofstream output(pmvs_option_file.c_str());
		if (!output.fail()) {
			output << (half_resolution ? "level 1" : "level 0") << std::endl
				<< "csize 2" << std::endl
				<< "threshold 0.5" << std::endl
				<< "wsize 7" << std::endl
				<< "minImageNum 3" << std::endl
				<< "CPU " << std::thread::hardware_concurrency() << std::endl
				<< "setEdge 0" << std::endl
				<< "useBound 0" << std::endl
				<< "useVisData 1" << std::endl
				<< "sequence -1" << std::endl
				<< "timages -1 0 " << count << std::endl
				<< "oimages -3" << std::endl;
		}
	}


	void write_vis_file(const std::string& vis_file,
		const std::vector<camera_params_t>& cameras,
		const std::vector<point_t>& points)
	{
		std::ofstream output(vis_file.c_str());
		if (output.fail()) {
			std::cerr << "could not open file: '" << vis_file << "'" << std::endl;
			return;
		}

		const int nCameras = (int)cameras.size();
		const int nPoints = (int)points.size();

		printf("Num cameras: %d\n", nCameras);

		/* Count the points that each pair of cameras shares. */
		std::vector<unsigned int> matches(nCameras * nCameras, 0);

		for (int i = 0; i < nPoints; i++) {
			const int nViews = (int)points[i].views.size();
			for (int j = 0; j < nViews; j++) {
				const int i1 = points[i].views[j].image;
				for (int k = j + 1; k < nViews; k++) {
					const int i2 = points[i].views[k].image;

					matches[i1 * nCameras + i2]++;
					matches[i2 * nCameras + i1]++;
				}
			}
		}

		output << "VISDATA" << std::endl;
		output << nCameras << std::endl;

		const unsigned int MATCH_THRESHOLD = 32;
		for (int i = 0; i < nCameras; i++) {
			std::vector<int> vis;
			for (int j = 0; j < nCameras; j++) {
				if (matches[i * nCameras + j] >= MATCH_THRESHOLD)
					vis.push_back(j);
			}

			const int nVis = (int)vis.size();
			output << i << " " << nVis;

			for (int j = 0; j < nVis; j++)
				output << " " << vis[j];

			output << std::endl;
		}
	}


	void undistort_image(const std::string& in,
		const camera_params_t& camera,
		const std::string& out)
	{
		LOG(DETAIL) << "Undistorting image " << file_system::simple_name(in) << std::endl;
		fflush(stdout);

		std::vector<unsigned char> img;
		int w = 0;
		int h = 0;
		int channels = 0;
		if (!ImageIO::load(in, img, w, h, channels, 3, false))
			return;

		std::vector<unsigned char> img_out(std::size_t(w) * h * 3, 0);

		const double f2_inv = 1.0 / (camera.f * camera.f);

		for (int y = 0; y < h; y++) {
			for (int x = 0; x < w; x++) {
				double x_c = x - 0.5 * w;
				double y_c = y - 0.5 * h;

				const double r2 = (x_c * x_c + y_c * y_c) * f2_inv;
				const double factor = 1.0 + camera.k[0] * r2 + camera.k[1] * r2 * r2;

				x_c = x_c * factor + 0.5 * w;
				y_c = y_c * factor + 0.5 * h;

				double rgb[3] = { 0.0, 0.0, 0.0 };
				if (x_c >= 0 && x_c < w - 1 && y_c >= 0 && y_c < h - 1)
					sample_rgb(img, w, h, x_c, y_c, rgb);

				const std::size_t i = (std::size_t(y) * w + x) * 3;
				img_out[i] = static_cast<unsigned char>(rgb[0]);
				img_out[i + 1] = static_cast<unsigned char>(rgb[1]);
				img_out[i + 2] = static_cast<unsigned char>(rgb[2]);
			}
		}

		ImageIO::save(out, img_out, w, h, 3, false);
	}

}
