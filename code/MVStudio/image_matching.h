#ifndef _IMAGE_MATCHING_H_
#define _IMAGE_MATCHING_H_



#include <string>
#include <vector>


class Project;

/**
 * @brief Runs the two SIFT steps of a project: key point extraction and image matching.
 *
 * @details The first step detects SIFT key points in every image and writes one .key file
 *      per image, plus the image list file (path, width, height and focal length). The
 *      second step matches the descriptors of every image pair and writes the match table.
 *      Both files are the input of the sparse reconstruction.
 *
 *      The class does not own the project.
 */
class ImageMatching {
public:
	/** @brief Makes a worker for a project. @param proj The project. It must stay alive. */
	explicit ImageMatching(Project* proj);
	virtual ~ImageMatching();

	/**
	 * @brief Runs the whole step: extraction, then matching.
	 * @details Does nothing when the project is invalid. Errors are written to the log;
	 *      the function has no return value.
	 */
	void apply();

private:
	struct ImageFeature;

	/**
	 * @brief Detects the SIFT key points of every image and writes the .key files.
	 * @details Also writes the image list file. An image that SiftGPU cannot read is
	 *      marked as ignored in the project. Images already marked as ignored are skipped,
	 *      so the key files and the list file keep the same image order.
	 * @return false when the step cannot run (invalid project, missing context, or I/O failure).
	 */
	bool extract_key_points(std::vector<ImageFeature>& image_features);

	/**
	 * @brief Matches the descriptors of every image pair and writes the match table.
	 * @details Uses the keys kept in memory by extract_key_points(), so the two calls must
	 *      run in this order, one after the other.
	 */
	void match_key_points(const std::vector<ImageFeature>& image_features);

private:
	Project*	project_;   ///< The project. Not owned.
} ;



#endif

