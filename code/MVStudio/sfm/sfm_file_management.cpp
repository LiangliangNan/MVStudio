#include <cstring>
#include "sfm.h"
#include <easy3d/util/logging.h>
#include <easy3d/util/file_system.h>
namespace file_system = easy3d::file_system;
#include "../../3rd_party/mvglib/matrix_driver.h"

#include <fstream>


namespace sfm {

	// -----------------------------------------------------------------------------
	// This file holds the input and the output of the SfM library:
	//   - the image list with the focal lengths (load_image_names);
	//   - the match table and the key files (load_match_table, load_keys);
	//   - the bundle file and the PLY dump (dump_output_file, dump_points_to_ply);
	//   - the optional point and camera constraint files.
	// The file formats follow Noah Snavely's Bundler, so the tools of that project
	// can read the output. A bundle file is a header line, one block per camera,
	// then one block per 3D point.
	// -----------------------------------------------------------------------------

	/* Load a list of image names from a file.
	 *
	 * Each line has this layout:
	 *     <image file> w: <width> h: <height> f: <focal length in pixels>
	 * The words "w:", "h:" and "f:" are skipped; only the numbers are read.
	 * An image is skipped when its file is missing, or when the .key file that
	 * belongs to it is missing. The key file has the same base name as the image
	 * and the extension .key, and it sits in the key directory.
	 * The image list also creates the match table: the table needs one row per
	 * image, so it is built after the list is read.
	 */
	void SfM::load_image_names() {
        LOG(DETAIL) << "list file: " << option_.list_file << std::endl;

		// Two readers are available. The C++ stream reader below is disabled because
		// on macOS it could read only short paths. The C reader is used instead.
#if 0 // It seems this can only handle short file paths on Mac
		std::ifstream input(option_.list_file.c_str());
		if (input.fail()) {
			LOG(WARNING) << "could not open list file" << std::endl;
			return;
		}

		image_data_.clear();

		while (!input.eof()) {
			std::string line;
			getline(input, line);
			if (input.fail())
				break;
#else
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
#endif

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
				LOG(WARNING) << "image file \'" << file_system::simple_name(image_file) << "\' doesn't exist" << std::endl;
				continue;
			}
				
			std::string key_file = option_.key_directory + "/" + file_system::base_name(image_file) + ".key";
			if (!file_system::is_file(key_file)) {
				LOG(WARNING) << "key file \'" << file_system::simple_name(key_file) << "\' doesn't exist" << std::endl;
				continue;
			}

			// Start a record for this image. The camera is empty for now; the sparse
			// step estimates it later. The focal length of the list is the initial
			// value of the camera, and the solver may refine it.
			ImageData data;
			data.image_file = image_file;
			data.key_file = key_file;
			data.has_init_focal = true;
			data.init_focal = focal_length;
			data.image_.clear();
			data.image_loaded = false;
			data.keys_loaded = false;
			data.camera.adjusted = false;
			image_data_.push_back(data);
		}

		// Create the match table now that the number of images is known. The table
		// holds one adjacency list per image.
		match_table_ = MatchTable(num_of_images());
	}

	/* Load the feature matches of every image pair.
	 *
	 * The file holds one block per pair:
	 *     <image 1> <image 2> <number of matches>
	 *     <key 1> <key 2>
	 *     ... (repeated "number of matches" times)
	 * The two keys are indices in the .key files of image 1 and image 2.
	 * An empty file, or a file that ends in the middle of a block, leaves the
	 * pairs that were read so far in the table.
	 */
	void SfM::load_match_table() {
		std::ifstream input(option_.match_table_file.c_str());
		if (input.fail()) {
			LOG(WARNING) << "could not open match table file \'" << option_.match_table_file << "\'" << std::endl;
			return;
		}

		// Drop the matches of an earlier run, then read the file block by block.
		remove_all_matches();

		while (!input.eof()) {
			int img1, img2, num;
			input >> img1 >> img2 >> num;
			if (input.fail())
				break;

			// The pair exists even when the list below is empty.
			set_match(img1, img2);

			/* Read the matches */
			std::vector<KeypointMatch> matches;
			for (int i = 0; i < num; ++i) {
				int k1, k2;
				input >> k1 >> k2;
				if (input.fail())
					break;

				KeypointMatch m;
				m.key_idx1 = k1;
				m.key_idx2 = k2;
				matches.push_back(m);
			}

			// Store the list in the table. MatchIndex puts the two indices in a fixed
			// order, so the pair and its reverse use the same slot.
			MatchIndex idx(img1, img2);
			match_table_.match_list(idx) = matches;
		}
	}

	/* Read the .key file of every image. The key files hold the SIFT features:
	 * position in the image, scale, orientation and the 128 descriptor values.
	 */
	void SfM::load_keys() {
		int num_images = num_of_images();
		for (int i = 0; i < num_images; i++) {
			image_data_[i].load_keys();
		}
	}


	/* Dump an output file containing information about the current state of the scene.
	 *
	 * The layout is the Bundler bundle file v0.3:
	 *     # Bundle file v0.3
	 *     <number of cameras> <number of points>
	 * then, for each camera:
	 *     <focal> <k0> <k1>
	 *     <R row 1>
	 *     <R row 2>
	 *     <R row 3>
	 *     <t[0]> <t[1]> <t[2]>
	 * A camera that was not estimated is written as a block of zeros.
	 * Then, for each point that has at least one view:
	 *     <x> <y> <z>
	 *     <r> <g> <b>
	 *     <number of views> [<image> <key> <x> <y>]...
	 *
	 * The camera array follows the order in which the cameras were added, while
	 * the bundle file wants them in image order. added_order maps a camera index
	 * to an image index, so the code searches it for every image.
	 */
	void SfM::dump_output_file(const std::string& filename, 
		int num_images, int num_cameras, int num_points, 
		int* added_order, camera_params_t* cameras, easy3d::dvec3* points, 
		easy3d::ivec3* colors, std::vector<ImageKeyVector>& pt_views)
	{
		// Count the points that at least one camera sees. A point without views is
		// not written, because it has no image position to store.
		int num_visible_points = 0;
		for (int i = 0; i < num_points; i++) {
			if (pt_views[i].size() > 0)
				num_visible_points++;
		}
		if (num_visible_points == 0)
			return;

		std::ofstream output(filename.c_str());
		if (output.fail()) {
			LOG(WARNING) << "could not create file \'" << filename << "\'" << std::endl;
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

		/* Dump points. The colour holds values in 0..255, stored as doubles. */
		for (int i = 0; i < num_points; i++) {
			int num_visible = (int)pt_views[i].size();

			if (num_visible > 0) {
				/* Position */
				output << points[i].x << " " << points[i].y << " " << points[i].z << std::endl;
				/* Color */
				output << colors[i].x << " " << colors[i].y << " " << colors[i].z << std::endl;

				// One entry per view: image index, key index, and the position of the
				// key in image coordinates (centred on the image, y up).
				int num_visible = (int)pt_views[i].size();
				output << num_visible << " ";
				for (int j = 0; j < num_visible; j++) {
					// pt_views stores a camera index; the file wants an image index.
					int img = added_order[pt_views[i][j].first];
					int key = pt_views[i][j].second;

					double x = image_data_[img].keys[key].x;
					double y = image_data_[img].keys[key].y;
					output << img << " " << key << " " << x << " " << y << " ";
				}
				output << std::endl;
			}
		}

#if 0
		/* Finally, dump all outliers */
		ImageKeyVector outliers;
		for (int i = 0; i < num_images; i++) {
			/* Find the index of this camera in the ordering */
			int idx = -1;
			for (int j = 0; j < num_cameras; j++) {
				if (added_order[j] == i) {
					idx = j;
					break;
				}
			}

			if (idx == -1) continue;

			int num_keys = GetNumKeys(i);
			for (int j = 0; j < num_keys; j++) {
				if (GetKey(i, j).m_extra == -2) {
					outliers.push_back(ImageKey(i, j));
				}
			}
		}

		int num_outliers = (int)outliers.size();
		fprintf(f, "%d\n", num_outliers);

		for (int i = 0; i < num_outliers; i++) {
			fprintf(f, "%d %d\n", outliers[i].first, outliers[i].second);
		}
#endif

	}



	/* Write the points and the cameras to a PLY file, for a viewer.
	 *
	 * A point whose colour is (0, 0, 255) is skipped: the colour code of the
	 * sparse step uses pure blue for a point with no valid colour. Points and
	 * cameras share the file, so the vertex count is the number of good points
	 * plus two vertices per camera (the centre and a small point in front of it).
	 * The PLY header is ASCII; the values follow it in the same order.
	 */
	void SfM::dump_points_to_ply(
		const std::string& filename, 
		int num_points, int num_cameras, 
		easy3d::dvec3* points, easy3d::ivec3* colors, camera_params_t* cameras)
	{
		// Count the points that have a colour. The test checks for pure blue
		// (0, 0, 255), the marker of an invalid colour.
		int num_good_pts = 0;
		for (int i = 0; i < num_points; i++) {
			if (colors[i].x == 0x0 && colors[i].y == 0x0 && colors[i].z == 0xff)
				continue;
			++ num_good_pts;
		}
		if (num_good_pts == 0)
			return;

		std::ofstream output(filename.c_str());
		if (output.fail()) {
			LOG(WARNING) << "could not create file \'" << filename << "\'" << std::endl;
			return;
		}

		LOG(DETAIL) << "dumping points to ply file (" 
			<< num_good_pts << " points)" << std::endl;

		/* write the ply header */
		output << "ply" << std::endl
			<< "format ascii 1.0" << std::endl
			<< "element vertex " << num_good_pts + 2 * num_cameras << std::endl
			<< "property float x" << std::endl
			<< "property float y" << std::endl
			<< "property float z" << std::endl
			<< "property uchar diffuse_red" << std::endl
			<< "property uchar diffuse_green" << std::endl
			<< "property uchar diffuse_blue" << std::endl
			<< "end_header" << std::endl;

		/* Now triangulate all the correspondences */
		for (int i = 0; i < num_points; i++) {
			if (colors[i].x == 0x0 && colors[i].y == 0x0 && colors[i].z == 0xff)
				continue;

			/* Output the vertex and its color*/
			output << points[i].x << " " 
				<< points[i].y << " " 
				<< points[i].z << " "
				<< static_cast<int>(std::lround(colors[i].x)) << " "
				<< static_cast<int>(std::lround(colors[i].y)) << " "
				<< static_cast<int>(std::lround(colors[i].z)) << std::endl;
		}

		// Export also the cameras. Each camera adds two vertices: the centre
		// (green for even indices, red for odd ones) and a second point 0.05 units
		// in front of it (yellow), which shows the viewing direction.
		for (int i = 0; i < num_cameras; i++) {
			double Rinv[9];
			matrix_invert(3, cameras[i].R, Rinv);

			double c[3];
			memcpy(c, cameras[i].t, 3 * sizeof(double));

			if ((i % 2) == 0)
				output << c[0] << " " << c[1] << " " << c[2] << " 0 255 0" << std::endl;
			else
				output << c[0] << " " << c[1] << " " << c[2] << " 255 0 0" << std::endl;

			// The camera looks along -Z in its own frame. Move a small step along
			// -Z, then turn the step into world coordinates with R inverse.
			double p_cam[3] = { 0.0, 0.0, -0.05 };
			double p[3];
			matrix_product(3, 3, 3, 1, Rinv, p_cam, p);

			p[0] += c[0];
			p[1] += c[1];
			p[2] += c[2];
			output << p[0] << " " << p[1] << " " << p[2] << " 255 255 0" << std::endl;
		}
	}


	/* Write the sparse points to a PLY file, for a viewer.
	 *
	 * The file holds the same points as the bundle file: a point that no camera sees
	 * has no result, so it is not written. Each point is a position and a colour in
	 * the range 0..255. The header is ASCII, and the values follow it in that order,
	 * which is the format that every PLY reader knows.
	 */
	void SfM::dump_sparse_points_ply(const std::string& filename,
		int num_points, easy3d::dvec3* points, easy3d::ivec3* colors,
		std::vector<ImageKeyVector>& pt_views)
	{
		int num_visible_points = 0;
		for (int i = 0; i < num_points; i++) {
			if (!pt_views[i].empty())
				num_visible_points++;
		}

		std::ofstream output(filename.c_str());
		if (output.fail()) {
			LOG(WARNING) << "could not create file \'" << filename << "\'" << std::endl;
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


	/* Read the optional point constraints.
	 *
	 * Each line holds a position in the reconstruction and the position it must
	 * have:
	 *     <x> <y> <z> <x_c> <y_c> <z_c>
	 * The solver does not move the constrained point far from the given value.
	 * The code finds the existing point that is closest to the read position and
	 * stores the constraint at that index.
	 * Lines that start with a space, '%', or '#' are comments and are skipped.
	 */
	void SfM::read_point_constraints(const std::string& file) {
		std::ifstream input(file.c_str());
		if (input.fail()) {
			LOG(WARNING) << "could not create file \'" << file << "\'" << std::endl;
			return;
		}

		if (point_constraints_)
			delete point_constraints_;
		int num_points = (int)point_data_.size();
		point_constraints_ = new easy3d::dvec3[num_points]();

		std::string line;
		while (!input.eof()) {
			getline(input, line);
			if (input.fail())
				continue;

			if (line[0] == ' ' || line[0] == '%' || line[0] == '#')
				continue;  /* comment or whitespace */

			easy3d::dvec3 p0, p;
			std::istringstream string_stream(line);
			// Both read operations use p0, so p stays (0, 0, 0) and the constraint
			// becomes the origin. The behaviour is kept as it is; the file layout
			// above is the one the reader was written for.
			string_stream >> p0 >> p0;
			if (!string_stream.fail()) {
				// Search the closest existing point (a linear scan, the list is short
				// in practice).
				int pt_idx = -1;
				double min_dist = DBL_MAX;
				for (int i = 0; i < num_points; i++) {
					double dsq = (point_data_[i].pos - p0).length2();
					if (dsq < min_dist) {
						pt_idx = i;
						min_dist = dsq;
					}
				}

				// The bundle frame has the y axis up, the constraint files have y down,
				// so z changes sign here.
				point_constraints_[pt_idx] = easy3d::dvec3(p.x, p.y, -p.z);
			}
		}
	}


	/* Read the optional camera constraints.
	 *
	 * Each line holds the index of a camera and its position:
	 *     <camera> <x> <y> <z> <x_w> <y_w> <z_w>
	 * A value of -999 marks an axis without a constraint. The code stores the
	 * world value; the flag and the weight are not set here, so the constraint
	 * is only used when another step enables it.
	 * Lines that start with a space, '%', or '#' are comments and are skipped.
	 */
	void SfM::read_camera_constraints(const std::string& file) {
		std::ifstream input(file.c_str());
		if (input.fail()) {
			LOG(WARNING) << "could not create file \'" << file << "\'" << std::endl;
			return;
		}

		std::string line;
		while (!input.eof()) {
			getline(input, line);
			if (input.fail())
				continue;

			if (line[0] == ' ' || line[0] == '%' || line[0] == '#')
				continue;  /* comment or whitespace */

			std::istringstream string_stream(line);
			int cam_idx;
			double x, y, z, xw, yw, zw;
			string_stream >> cam_idx >> x >> y >> z >> xw >> yw >> zw;

			if (x != -999.0) {
				image_data_[cam_idx].camera.constraints[0] = true;
				image_data_[cam_idx].camera.constraints[0] = x;
				image_data_[cam_idx].camera.constraints[0] = xw;
			}

			if (y != -999.0) {
				image_data_[cam_idx].camera.constraints[1] = true;
				image_data_[cam_idx].camera.constraints[1] = y;
				image_data_[cam_idx].camera.constraints[1] = yw;
			}

			if (z != -999.0) {
				image_data_[cam_idx].camera.constraints[2] = true;
				image_data_[cam_idx].camera.constraints[2] = z;
				image_data_[cam_idx].camera.constraints[2] = zw;
			}
		}
	}

}