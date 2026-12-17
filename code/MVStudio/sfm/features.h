#ifndef SFM_FEATURES_H
#define SFM_FEATURES_H

/*
 * Image features: the key points of one image, the matches between two images,
 * the key file reader, and the image data (pixels, keys and their colors).
 */

#include <algorithm>
#include <string>
#include <vector>


namespace sfm {

	/*
	 * One key point of one image: a small feature found by SIFT.
	 *
	 * The coordinates are in pixels. The direction of y depends on the caller:
	 * the files store y from the top of the image, and ImageData::load_keys()
	 * flips it and moves the origin to the image centre.
	 */
	struct Keypoint {
		float x = 0.0f;				// horizontal position in pixels, positive to the right
		float y = 0.0f;				// vertical position in pixels, see the comment above
		unsigned char r = 0;		// color of the feature, read from the image
		unsigned char g = 0;
		unsigned char b = 0;
		int extra = -1;				// index of the 3D point, or -1 when the key has none
		int track = -1;				// index of the track of this key, or -1
	};

	/*
	 * One match between two keys of two images. The two indices address the key
	 * lists of the two images of the pair; they are not global point indices.
	 */
	struct KeypointMatch {
		KeypointMatch() = default;
		KeypointMatch(int idx1, int idx2) : key_idx1(idx1), key_idx2(idx2) { }

		int key_idx1 = 0;	// key index in the first image
		int key_idx2 = 0;	// key index in the second image
	};


	/* Returns the number of keys in a .key file, or 0 on error. It reads the
	 * header only. */
	int read_num_of_keys(const std::string& filename);

	/*
	 * Binary reader, the usual format of SiftGPU. The file starts with two 4-byte
	 * integers: the count and the descriptor length (128). After them, one record
	 * per key: 4 floats (y, x, scale, orientation) and 128 descriptor values.
	 * The reader keeps x and y only. Returns false when the file does not open.
	 */
	bool read_keys_binary(const std::string& filename, std::vector<Keypoint>& keys);


	/* Reads the color of an 8-bit RGB image at the point (x, y) with bilinear
	 * interpolation. The image is stored as width * height * 3 bytes. The result is
	 * in [0, 255]. The point is clamped to the image. */
	inline void sample_rgb(
		const std::vector<unsigned char>& image, int width, int height,
		double x, double y, double rgb[3])
	{
		if (width < 1 || height < 1 || image.size() < std::size_t(width) * height * 3) {
			rgb[0] = rgb[1] = rgb[2] = 0.0;
			return;
		}

		x = std::min(std::max(x, 0.0), width - 1.0);
		y = std::min(std::max(y, 0.0), height - 1.0);

		const int x0 = static_cast<int>(x);
		const int y0 = static_cast<int>(y);
		const int x1 = std::min(x0 + 1, width - 1);
		const int y1 = std::min(y0 + 1, height - 1);
		const double fx = x - x0;
		const double fy = y - y0;

		const auto at = [&](int px, int py, int c) {
			return static_cast<double>(image[(std::size_t(py) * width + px) * 3 + c]);
		};

		for (int c = 0; c < 3; ++c) {
			const double top = (1.0 - fx) * at(x0, y0, c) + fx * at(x1, y0, c);
			const double bottom = (1.0 - fx) * at(x0, y1, c) + fx * at(x1, y1, c);
			rgb[c] = std::min(std::max((1.0 - fy) * top + fy * bottom, 0.0), 255.0);
		}
	}


	/*
	 * One input image of the reconstruction, with its key points.
	 *
	 * The object loads the pixels only when a step needs them, and unloads them
	 * after the step. The keys stay loaded once a step reads them.
	 *
	 * Coordinates of the keys: the loader converts the stored pixel row and column
	 * to a system with the origin at the image centre and y up. The units are pixels,
	 * with a half-pixel convention: the centre of the image is (0, 0).
	 */
	class ImageData
	{
	public:
		ImageData() = default;
		~ImageData();

		/* Returns the image width in pixels, or -1 on error. It reads the size from
		 * the image header when the pixels are not loaded, and caches the result. */
		int width();
		/* Returns the image height in pixels, or -1 on error. */
		int height();

		/* Loads the pixels as 8-bit RGB, 3 bytes per pixel, into image_. */
		void load_image();
		/* Frees the pixels and the memory of the buffer. */
		void unload_image();

		/* Returns the number of keys of this image, or 0 on error. */
		int num_of_keys();

		/* Reads the .key file and converts the keys to the system of this class:
		 * y is flipped (the file has y down) and the origin moves to the centre. */
		void load_keys();
		/* Frees the keys. */
		void unload_keys();

		/* Reads the color of every key from the image (bilinear sample) and stores
		 * it in the key fields r, g, b. */
		void load_key_colors();

	public:
		std::vector<Keypoint>	keys;			// key points in this image
		std::vector<bool>		key_flags;		// visited flag used while building tracks
		std::vector<int>		visible_points;	// indices of points visible in this image
		std::vector<int>		visible_keys;	// key indices of the visible points, same order

		/* Radial distortion parameters from a calibration file. */
		bool					known_intrinsics = false;
		double					K[9] = { 0 };	// camera matrix, row-major 3x3, pixels
		double					k[5] = { 0 };	// radial distortion terms

		bool					ignore_in_bundle = false;	// skip this image in the reconstruction

		bool					image_loaded = false;	// true while the pixels are in image_
		bool					keys_loaded = false;	// true while the keys are in keys
		std::string				image_file;		// path of the image file
		std::string				key_file;		// path of the .key file of this image

		std::vector<unsigned char> image_;		// 8-bit RGB, 3 bytes per pixel

		double					init_focal = 0.0;	// initial focal length in pixels, 0 means unknown

		/* Optional camera position constraints (translation only). */
		bool					camera_constrained[3] = { false, false, false };
		double					camera_constraints[3] = { 0.0, 0.0, 0.0 };

	private:
		/* Read the image size from the file header and cache it. */
		bool					read_size();

		int						width_ = 0;		// cached width in pixels
		int						height_ = 0;	// cached height in pixels
		bool					cached_size_ = false;
		int						num_keys_ = 0;	// cached number of keys
		bool					cached_keys_ = false;
	};

}

#endif // SFM_FEATURES_H
