#ifndef _SFM_KEYS_H_
#define _SFM_KEYS_H_

#include <cmath>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <vector>
#include <string>


namespace sfm {

	/*
	 * One key point of one image: a small feature found by SIFT.
	 *
	 * The coordinates are in pixels. The direction of y depends on the caller:
	 * the files store y from the top of the image, and ImageData::load_keys()
	 * flips it and moves the origin to the image centre.
	 *
	 * This class keeps the position and the color only. The descriptor is in the
	 * .key file, but the reader does not copy it here (see keys.cpp).
	 */
	class Keypoint {
	public:
		// Creates a key at the origin, black, with both indices at -1 (unused).
		Keypoint() : x(0), y(0), r(0), g(0), b(0), extra(-1), track(-1) {}
		// Creates a key at (x, y) in pixels, black, with both indices at -1.
		Keypoint(float _x, float _y) : x(_x), y(_y), r(0), g(0), b(0), extra(-1), track(-1) {}

		virtual ~Keypoint() {}

		// Returns no descriptor in this version; always nullptr. It exists so that a
		// derived class can return the descriptor of the feature.
		virtual unsigned char *desc() { return nullptr; }

		// Horizontal position in pixels, subpixel accuracy. Positive to the right.
		float x;
		// Vertical position in pixels, subpixel accuracy. The direction depends on
		// the caller, see the class comment.
		float y;			/* Subpixel location of keypoint. */

		// Color of the feature, read from the image: red.
		unsigned char r;
		// Color of the feature: green.
		unsigned char g;
		// Color of the feature: blue.
		unsigned char b;	/* Color of this key */

		// Free 4-byte slot used by the track code. -1 means "not in a track yet".
		int extra;  /* 4 bytes of extra storage */
		// Index of the track of this key, or -1 when the key has no track.
		int track;  /* Track index this point corresponds to */
	};



	/* Data struct for matches */
	/*
	 * One match between two keys of two images. The two indices address the key
	 * lists of the two images of the pair; they are not global point indices.
	 */
	class KeypointMatch {
	public:
		// Creates a match with two undefined indices.
		KeypointMatch() { }
		// Creates a match between key_idx1 of the first image and key_idx2 of the second.
		KeypointMatch(int idx1, int idx2) : key_idx1(idx1), key_idx2(idx2) { }

		int key_idx1, key_idx2;  // key indices in the first and in the second image
	};


	/*
	 * Returns the number of keys in a file.
	 *
	 * The function tries the binary .key format first. When the file opens, the
	 * first 4 bytes are the count. When the file does not open as binary, the
	 * function tries the text format, where the first two integers are the count
	 * and the descriptor length. Returns 0 on error. It does not read the keys.
	 */
	int read_num_of_keys(const std::string& filename);

	/* Read keypoints from the given file name and return the list of
	 * keypoints.  The file format starts with 2 integers giving the total
	 * number of keypoints and the size of descriptor vector for each
	 * keypoint (currently assumed to be 128). Then each keypoint is
	 * specified by 4 floating point numbers giving subpixel row and
	 * column location, scale, and orientation (in radians from -PI to
	 * PI).  Then the descriptor vector for each keypoint is given as a
	 * list of integers in range [0,255]. */
	/*
	 * Text reader. The numbers of one key are on one line: row (y), column (x),
	 * scale, orientation, then the 128 descriptor values. Note the order: row
	 * comes first, column second. The reader keeps x and y only.
	 * The descriptor length must be 128, else the function fails.
	 * Returns false on a format error; the list then holds the keys read so far.
	 */
	bool read_keys_ascii(const std::string& filename, std::vector<Keypoint>& keys);
	/*
	 * Binary reader, the usual format of SiftGPU. The file starts with two
	 * 4-byte integers: the count and the descriptor length (128). After them, one
	 * record per key: 4 floats (y, x, scale, orientation) and 128 signed chars.
	 * The reader keeps x and y only.
	 * Returns false when the file does not open; it does not check the length of
	 * the data.
	 */
	bool read_keys_binary(const std::string& filename, std::vector<Keypoint>& keys);
}


#endif 
