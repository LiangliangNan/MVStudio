#include "features.h"

#include <easy3d/fileio/image_io.h>
#include <3rd_party/stb/stb_image.h>

#include <fstream>
#include <iostream>


using easy3d::ImageIO;

namespace sfm {

	int read_num_of_keys(const std::string& filename) {
		std::ifstream input(filename.c_str(), std::fstream::binary);
		if (input.fail()) {
			std::cerr << "could not open file: '" << filename << "'" << std::endl;
			return 0;
		}

		int num = 0;
		input.read((char*)(&num), sizeof(int));
		if (input.fail()) {
			std::cerr << "Invalid key point file." << std::endl;
			return 0;
		}
		return num;
	}


	bool read_keys_binary(const std::string& filename, std::vector<Keypoint>& keys) {
		std::ifstream input(filename.c_str(), std::fstream::binary);
		if (input.fail()) {
			std::cerr << "could not open file: '" << filename << "'" << std::endl;
			return false;
		}

		int num = 0, dim = 0;
		input.read((char*)(&num), sizeof(int));
		input.read((char*)(&dim), sizeof(int));

		keys.resize(num);

		// One record of the file: 4 floats (y, x, scale, orientation) and 128
		// descriptor values. The order matters: row (y) comes first.
		struct keypt_t {
			float y;
			float x;
			float scale;
			float orient;
			int desc[128];
		};
		std::vector<keypt_t> info(num);

		input.read((char*)info.data(), sizeof(keypt_t) * num);
		for (int i = 0; i < num; i++) {
			keys[i].x = info[i].x;
			keys[i].y = info[i].y;
		}

		return true;
	}


	ImageData::~ImageData() {
		if (image_loaded)
			unload_image();
	}

	bool ImageData::read_size() {
		if (image_loaded || cached_size_)
			return true;

		int w = -1, h = -1;
		if (stbi_info(image_file.c_str(), &w, &h, nullptr) == 0)
			return false;

		width_ = w;
		height_ = h;
		cached_size_ = true;
		return true;
	}

	int ImageData::width() {
		return read_size() ? width_ : -1;
	}

	int ImageData::height() {
		return read_size() ? height_ : -1;
	}

	void ImageData::load_image() {
		if (image_loaded && !image_.empty())
			return;

		int channels = 0;
		if (ImageIO::load(image_file, image_, width_, height_, channels, 3, false))
			image_loaded = true;
	}

	void ImageData::unload_image() {
		if (!image_loaded)
			return;

		image_.clear();
		image_.shrink_to_fit();
		image_loaded = false;
	}

	int ImageData::num_of_keys() {
		if (keys_loaded)
			return (int)keys.size();

		if (!cached_keys_) {
			num_keys_ = read_num_of_keys(key_file);
			cached_keys_ = true;
		}
		return num_keys_;
	}

	void ImageData::load_keys() {
		if (keys_loaded)
			return;

		std::vector<Keypoint> kps;
		if (!read_keys_binary(key_file, kps))
			return;

		// Flip y-axis and move the image center to the origin.
		const int w = width();
		const int h = height();
		for (int i = 0; i < (int)kps.size(); i++) {
			kps[i].y = h - kps[i].y - 1.0f;
			kps[i].x -= 0.5f * (w - 1);
			kps[i].y -= 0.5f * (h - 1);
		}

		keys = kps;
		keys_loaded = true;
	}

	void ImageData::unload_keys() {
		keys.clear();
		keys_loaded = false;
	}

	void ImageData::load_key_colors() {
		bool unload = false;
		if (!image_loaded) {
			load_image();
			unload = true;
		}

		const int w = width();
		const int h = height();
		const int num_keys = (int)keys.size();

		for (int i = 0; i < num_keys; i++) {
			double x = keys[i].x;
			double y = keys[i].y;

			double rgb[3];
			sample_rgb(image_, w, h, x + 0.5 * w, y + 0.5 * h, rgb);

			keys[i].r = static_cast<unsigned char>(rgb[0]);
			keys[i].g = static_cast<unsigned char>(rgb[1]);
			keys[i].b = static_cast<unsigned char>(rgb[2]);
		}

		if (unload)
			unload_image();
	}

}
