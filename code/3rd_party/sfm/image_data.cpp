#include "image_data.h"
#include "image_sample.h"

#include <easy3d/fileio/image_io.h>
#include <3rd_party/stb/stb_image.h>


using easy3d::ImageIO;

namespace sfm {

	ImageData::ImageData()
		: ignore_in_bundle(false)
		, image_loaded(false)
		, keys_loaded(false)
		, width_(0)
		, height_(0)
		, cached_size_(false)
		, num_keys_(0)
		, cached_keys_(false)
		, has_init_focal(false)
		, init_focal(0.0)
		, known_intrinsics(false)
	{
	}

	ImageData::~ImageData() {
		if (image_loaded)
			unload_image();
	}

	int ImageData::width() {
		if (image_loaded)
			return width_;
		else {
			if (cached_size_)
				return width_;

			int w = -1;
			int h = -1;
			if (stbi_info(image_file.c_str(), &w, &h, nullptr) != 0) {
				width_ = w;
				height_ = h;
				cached_size_ = true;
				return width_;
			}
			return -1; // error 
		}
	}


	int ImageData::height() {
		if (image_loaded)
			return height_;
		else {
			if (cached_size_)
				return height_;

			int w = -1;
			int h = -1;
			if (stbi_info(image_file.c_str(), &w, &h, nullptr) != 0) {
				width_ = w;
				height_ = h;
				cached_size_ = true;
				return height_;
			}
			return -1; // error 
		}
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

	int  ImageData::num_of_keys() {
		if (keys_loaded) {
			return (int)keys.size();
		}
		else {
			if (!cached_keys_)
				num_keys_ = read_num_of_keys(key_file);

			return num_keys_;
		}
	}

	void ImageData::load_keys() {
		if (keys_loaded)
			return;   /* Already loaded the keys */

		// Try to read data from a key point file
		std::vector<Keypoint> kps;
		//if (!read_keys_ascii(key_file, kps))
		if (!read_keys_binary(key_file, kps))
				return;

		// Flip y-axis to make things easier
		for (int i = 0; i < (int)kps.size(); i++) {
			kps[i].y = height() - kps[i].y - 1.0f;
		}

		// Now make the image center the origin
		for (int i = 0; i < (int)kps.size(); i++) {
			kps[i].x -= 0.5f * (width() - 1);
			kps[i].y -= 0.5f * (height() - 1);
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

		int w = width();
		int h = height();

		int num_keys = (int)keys.size();

		for (int i = 0; i < num_keys; i++) {
			double x = keys[i].x;
			double y = keys[i].y;

			double rgb[3];
			sfm::sample_rgb(image_, w, h, x + 0.5 * w, y + 0.5 * h, rgb);

			keys[i].r = static_cast<unsigned char>(rgb[0]);
			keys[i].g = static_cast<unsigned char>(rgb[1]);
			keys[i].b = static_cast<unsigned char>(rgb[2]);
		}

		if (unload)
			unload_image();
	}
}