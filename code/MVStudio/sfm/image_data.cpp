#include "image_data.h"
#include "image_sample.h"

#include <easy3d/fileio/image_io.h>
#include <3rd_party/stb/stb_image.h>


using easy3d::ImageIO;

namespace sfm {

	/*
	 * The widths, the height, the key count and the focal length start at zero and
	 * are marked as not valid. The members without a value in this list (the keys,
	 * the camera and K, k) are default-constructed by their own types.
	 */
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

	/*
	 * Returns the width in pixels.
	 * When the pixels are loaded, the value is known. Otherwise the function reads
	 * the size from the image header with stb_image. This reads a few bytes only,
	 * not the whole image. The result is cached, so later calls cost nothing.
	 * Returns -1 when the header cannot be read.
	 */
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


	/*
	 * Returns the height in pixels. It works like width(): the value comes from the
	 * loaded pixels, from the header, or from the cache. Returns -1 on error.
	 */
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

	/*
	 * Loads the pixels of image_file as 8-bit RGB (3 channels) into image_ and sets
	 * width_ and height_. Does nothing when the pixels are already in memory.
	 * When the file cannot be read, image_loaded stays false and width() and
	 * height() continue to report from the header.
	 */
	void ImageData::load_image() {
		if (image_loaded && !image_.empty())
			return;

		int channels = 0;
		if (ImageIO::load(image_file, image_, width_, height_, channels, 3, false))
			image_loaded = true;
	}

	/*
	 * Frees the pixel buffer. shrink_to_fit() gives the memory back to the system;
	 * without it the vector keeps the capacity and the image data stays allocated.
	 * The size cache (width_, height_) stays valid after this call.
	 */
	void ImageData::unload_image() {
		if (!image_loaded)
			return;
		
		image_.clear();
		image_.shrink_to_fit();

		image_loaded = false;
	}

	/*
	 * Returns the number of keys. When the keys are loaded, the count is the size of
	 * the list. Otherwise the function reads the count from the first 4 bytes of the
	 * .key file and caches it. Returns 0 when the file cannot be read.
	 */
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

	/*
	 * Reads the keys of the .key file and converts their coordinates.
	 *
	 * Step 1: the file stores y from the top of the image (y down). This code flips
	 * y, so y grows upwards: y = height - y - 1.
	 * Step 2: the origin moves from the top-left corner to the centre of the image:
	 * x -= 0.5 * (width - 1) and y -= 0.5 * (height - 1).
	 *
	 * The rest of the file (scale, orientation, descriptor) is not kept in this
	 * version, see keys.cpp. On a read error the object keeps its old state.
	 */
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

	/*
	 * Frees the key list. The count cache is not changed; num_of_keys() reads the
	 * file again when needed.
	 */
	void ImageData::unload_keys() {
		keys.clear();
		keys_loaded = false;
	}

	/*
	 * Reads the color of every key from the image and stores it in the key itself
	 * (fields r, g, b). The sample uses bilinear interpolation.
	 *
	 * The key coordinates have the origin at the image centre, so the function adds
	 * half of the width and half of the height to get pixel coordinates.
	 *
	 * The pixels are loaded when needed and unloaded again after this call, so a
	 * color read does not keep a large buffer in memory.
	 */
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