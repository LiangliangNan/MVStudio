#ifndef _SFM_IMAGE_DATA_H_
#define _SFM_IMAGE_DATA_H_

#include "keys.h"

#include "camera.h"

#include <string>
#include <vector>


namespace sfm {

	/*
	 * One input image of the reconstruction, with its key points and its camera.
	 *
	 * The object does not hold the pixels and the keys all the time. It loads them
	 * when a step needs them and unloads them after the step, so a large image set
	 * does not use much memory.
	 *
	 * Coordinates of the keys: the loader converts the stored pixel row and column
	 * to a system with the origin at the image centre and y up. x grows to the
	 * right, y grows upwards. The units are pixels, with a half-pixel convention:
	 * the centre of the image is (0, 0) and the centre of the top-left pixel is
	 * about (-0.5 * (width - 1), -0.5 * (height - 1)).
	 */
	class ImageData
	{
	public:
		// Creates an empty object. The file names must be set before a load call.
		ImageData();
		// Unloads the pixels if they are still in memory.
		~ImageData();

		// Returns the image width in pixels, or -1 on error. It reads the size from
		// the image header when the pixels are not loaded, and caches the result.
		int  width();
		// Returns the image height in pixels, or -1 on error. Same caching as width().
		int  height();

		// Loads the pixels as 8-bit RGB, 3 bytes per pixel, into image_.
		// Does nothing when the pixels are already loaded.
		void load_image();
		// Frees the pixels and the memory of the buffer.
		void unload_image();

		// Returns the number of keys of this image, or 0 on error. It reads the
		// count from the .key file and caches it when the keys are not loaded.
		int  num_of_keys();

		// Reads the .key file and converts the keys to the system of this class:
		// y is flipped (the file has y down) and the origin moves to the centre.
		void load_keys();
		// Frees the keys.
		void unload_keys();

		// Reads the color of every key from the image (bilinear sample) and stores
		// it in the key fields r, g, b. The pixels are loaded and unloaded when needed.
		void load_key_colors();

	public:
		std::vector<Keypoint>	keys;			// Key points in this image
		// One flag per key. False removes the key from the reconstruction.
		std::vector<bool>		key_flags;
		std::vector<int>		visible_points;	// Indices of points visible in this image
		// Indices of the keys that are part of a visible point, in the same order as
		// visible_points.
		std::vector<int>		visible_keys;
		Camera			camera;			// Information on the camera used to capture this image

		/* Radial distortion parameters */
		// True when K and k come from a calibration file and not from the bundle.
		bool			known_intrinsics;
		// Camera matrix, row-major, 3 x 3. The units of the focal terms are pixels.
		double		K[9];
		// Radial distortion terms of the camera (2 coefficients used here).
		double		k[5];

		bool			ignore_in_bundle;  /* Ignore this image during bundle adjustment */

		// True while the pixels of the image are in image_.
		bool			image_loaded;
		// True while the keys are in keys.
		bool			keys_loaded;
		std::string		image_file;   // Path of the image file
		std::string		key_file;     // Path of the .key file of this image

		std::vector<unsigned char> image_;   // 8-bit RGB, 3 bytes per pixel

		// Focal length parameters
		bool			has_init_focal;	// Do we have an initial focal length?
		// Initial focal length in pixels, taken from the image list. 0 means unknown.
		double			init_focal;		// Initial focal length

	private:
		int				width_;   // cached width in pixels
		int				height_;		// Cached height in pixels
		bool			cached_size_;  // true when width_ and height_ are valid

		int				num_keys_;      // Cached number of keys
		bool			cached_keys_;   // true when num_keys_ is valid

	};

}


#endif /* __IMAGE_DATA_H__ */
