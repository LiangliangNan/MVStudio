/**
 * @file image_matching.cpp
 * @brief Implements the SIFT key point extraction and the SIFT image matching.
 *
 * @details Two steps:
 *      1. extract_key_points() runs SiftGPU on every image. For each image it writes
 *         <keys>/<name>.key (the key points and the descriptors) and appends one line to
 *         the image list file: "<absolute path> w: <width> h: <height> f: <focal>".
 *      2. match_key_points() runs SiftMatchGPU on every image pair and writes the match
 *         table. Each pair is two lines: "<i>   <j>" and the number of matches, then one
 *         line "<key index in i> <key index in j>" per match, then an empty line.
 *
 *      The sparse reconstruction reads both files. The image order of the list file and
 *      the order of the matches is the order of project_->images, without the ignored
 *      images.
 */

#include "image_matching.h"

#include "project.h"

#include <easy3d/util/file_system.h>
namespace file_system = easy3d::file_system;
#include "sfm/progress.h"
#include <easy3d/util/logging.h>
#include <easy3d/util/stop_watch.h>
//include the header files for SiftGPU and SiftMatchGPU
#include "../../3rd_party/SiftGPU/SiftGPU.h"
#include "../../3rd_party/SiftGPU/SiftMatch.h"

#include <algorithm>
#include <array>
#include <memory>


/**
 * @brief The key points and the descriptors of one image, kept in memory between the
 *      extraction step and the matching step.
 * @details Avoids reading the .key files back from the disk before matching.
 */
struct ImageFeature {
	std::vector<SiftGPU::SiftKeypoint>	keys;         ///< The key points: position, scale, orientation.
	std::vector<float>			descriptors;  ///< 128 floats per key, in the same order as keys.
};

/// The keys of every image, in the order of project_->images. Filled by extract_key_points().
std::vector<ImageFeature>  image_features;


/**
 * @brief Keeps the project that holds the images and the folders of the keys.
 * @param proj The project. It must stay alive while this object runs.
 */
ImageMatching::ImageMatching(Project* proj)
	: project_(proj)
{
}

ImageMatching::~ImageMatching() {
}



/**
 * @brief Runs the two steps, one after the other, and logs the time of each.
 * @details Leaves the step when the project is invalid. The functions that follow log
 *      their own errors and return without throwing.
 */
void ImageMatching::apply() {
	if (!project_ || !project_->is_valid()) {
		LOG(WARNING) << "image matching skipped: the project is not valid" << std::endl;
		return;
	}

	// A header separates the steps in the log.
	LOG(INFO) << "=== image matching ===" << std::endl;

	image_features.clear();
	easy3d::StopWatch w;

	LOG(DETAIL) << "extracting key points..." << std::endl;
	extract_key_points();
	LOG(INFO) << "key points extracted in " << w.elapsed_seconds() << " seconds" << std::endl;

	w.start();
	LOG(DETAIL) << "matching the images..." << std::endl;
	match_key_points();
	LOG(INFO) << "images matched in " << w.elapsed_seconds() << " seconds" << std::endl;
}



/**
 * @brief Detects SIFT key points in every image; writes the .key files and the list file.
 * @details For each image of the project that is not ignored:
 *      - runs SiftGPU on the image file;
 *      - saves the keys to <keys>/<image name>.key;
 *      - appends "<path> w: <w> h: <h> f: <f>" to the list file. The focal length is
 *        not read from the image: it is estimated as 1.2 * max(width, height), the same
 *        rule as the Bundler examples for images without EXIF data;
 *      - keeps the keys and the descriptors in image_features for the matching step.
 *
 *      An image that SiftGPU cannot process is marked as ignored in the project, so the
 *      remaining steps skip it. A canceled progress stops the loop and leaves the files
 *      that are already written.
 */
void ImageMatching::extract_key_points() {
	if (!project_ || !project_->is_valid()) {
		LOG(WARNING) << "invalid project" << std::endl;
		return;
	}

	// The list file is written from the start: it stays in the order of project_->images.
	std::ofstream output(project_->sfm_list_file.c_str());
	if (output.fail()) {
		LOG(ERROR) << "could not write focal length file \'" << project_->sfm_list_file << "\'" << std::endl;
		return;
	}

	std::unique_ptr<SiftGPU> sift(CreateNewSiftGPU());

	//Create a context for computation, and SiftGPU will be initialized automatically 
	//The same context can be used by SiftMatchGPU.
	// Liangliang: I already have a OpenGL context. Just use it.
	if (sift->CreateContextGL() == SiftGPU::SIFTGPU_NOT_SUPPORTED) {
		LOG(ERROR) << "SiftGPU not supported" << std::endl;
        return;
	}

	// The SiftGPU options:
	//   -fo -1    start at octave -1, so small images still give enough keys;
	//   -v 0      no screen output (the log takes the important lines);
	//   -tc2 7680 soft limit of 7680 features per image (the GPU memory stays bounded);
	//   -b        bundle the descriptors as bytes, the layout that matching expects;
	//   -nomc     do not shrink the image to fit the GPU memory.
	const char* argv[] = { "-fo", "-1", "-v", "0", "-tc2", "7680", "-b", "-nomc" };
	int argc = sizeof(argv) / sizeof(argv[0]);
	sift->ParseParam(argc, const_cast<char**>(argv));

	// Only -dw, -ofix, -ofix-not, -fo, -unn, -maxd and -b can change after ParseParam.
	// For any other option the library must be unloaded and a new instance created.
	//sift->SetMaxDimension(8000);

	image_features.clear();

	LOG(DETAIL) << project_->images.size() << " images in the project" << std::endl;

	// One progress step per project image, ignored images included, so the count matches.
	ProgressLogger progress(int(project_->images.size()));
	for (std::size_t i = 0; i < project_->images.size(); ++i) {
		if (progress.is_canceled()) {
			image_features.clear();
			return;
		}
		if (project_->images[i].ignored)
			continue;

		// SiftGPU needs the legacy OpenGL functions; the viewer runs the step inside a
		// context that has them (see MvsViewer::with_legacy_context()).
		if (sift->CreateContextGL() == SiftGPU::SIFTGPU_NOT_SUPPORTED) {
			LOG(ERROR) << "SiftGPU not supported" << std::endl;
			break;
		}

		const std::string& name = project_->images[i].file;
		if (!sift->RunSIFT(name.c_str())) {
			// The file is missing or cannot be decoded: drop the image from the project.
			LOG(WARNING) << "processing image \'" << file_system::simple_name(name) << "\' failed" << std::endl;
			project_->set_ignore_image(name, true);
			continue;
		}

		// One .key file per image, named after the image.
		std::string sift_file = project_->sfm_keys_dir + '/' + file_system::base_name(name) + ".key";
		sift->SaveSIFT(sift_file.c_str());

		// The size is the size that SiftGPU worked on (after any internal rescaling).
		int image_width, image_height;
		sift->GetImageDimension(image_width, image_height);
		float focal_length_in_pixels = 1.2f * std::max(image_width, image_height);
		output << file_system::absolute_path(project_->images[i].file) 
			<< " w: " << image_width 
			<< " h: " << image_height << " f: " << focal_length_in_pixels << std::endl;

		int num = sift->GetFeatureNum();	// get feature count
		// The number of key points of each image goes to the file of the log, not to the panel.
		LOG(FILE) << file_system::simple_name(name) << ": " << num << " key points" << std::endl;
  
		// Read the keys back from the GPU: faster than reading the .key file again.
		std::vector<SiftGPU::SiftKeypoint> keys;
		std::vector<float> descriptors;

		if (num > 0) {
			keys.resize(num);
			descriptors.resize(num * 128);   // 128 floats per descriptor
			//reading back feature vectors is faster than writing files
			//if you don't need keys or descriptors, just put NULLs here
			sift->GetFeatureVector(&keys[0], &descriptors[0]);
			//this can be used to write your own sift file.
		}

		ImageFeature feature;

		feature.keys = keys;
		feature.descriptors = descriptors;
		image_features.push_back(feature);

		progress.next();
	}

}


/**
 * @brief Matches the descriptors of every image pair and writes the match table.
 * @details The match table has one record per pair (i < j, all pairs, not only the
 *      neighbours): a line with the two image indices, a line with the match count, one
 *      line per match with the two key indices, then an empty line. Pairs whose match
 *      list the sparse reconstruction rejects (fewer than min_num_feat_matches) are still
 *      written; the reconstruction applies that minimum.
 *
 *      The image indices are indices into image_features, that is, into the list file,
 *      not necessarily the indices in project_->images.
 */
void ImageMatching::match_key_points() {
	if (!project_ || !project_->is_valid()) {
		LOG(WARNING) << "invalid project" << std::endl;
		return;
	}

	// save the matches into a file
	std::string match_table_file = project_->sfm_match_table_file;
	std::ofstream output(match_table_file.c_str());
	if (output.fail()) {
		LOG(ERROR) << "could not write matches file \'" << match_table_file << "\'" << std::endl;
		return;
	}

	int num = (int)image_features.size();

	// The matcher holds one N x N matrix of descriptor dot products on the GPU
	// (4 bytes per entry). Size it for the image with the most features, and cap it
	// to keep the memory bounded (about 600 MB at 12288 features). Features past
	// the cap are not matched. SiftMatchGL also clamps N to the GL texture limit.
	int max_num_features = 1024;
	for (const ImageFeature& feature : image_features)
		max_num_features = std::max(max_num_features, (int)feature.keys.size());
	const int MAX_MATCH_FEATURES = 12288;
	max_num_features = std::min(max_num_features, MAX_MATCH_FEATURES);

	//Before initialization, you can choose between GLSL, and CUDA(if compiled). 
	//matcher->SetLanguage(SiftMatchGPU::SIFTMATCH_CUDA); // +i for the (i+1)-th device
	std::unique_ptr<SiftMatchGPU> matcher = std::make_unique<SiftMatchGPU>(max_num_features);

	// One progress step per image pair: n*(n-1)/2.
	ProgressLogger progress(num * (num - 1) / 2);

	for ( int i = 0; i < num; ++i) {
		const std::vector<SiftGPU::SiftKeypoint>& keys1 = image_features[i].keys;
		const std::vector<float>& descriptors1 = image_features[i].descriptors;
		int num1 = (int)keys1.size();
		if (num1 == 0)
			continue;   // an image without keys has no pair

		for ( int j = i+1; j < num; ++j) {
			const std::vector<SiftGPU::SiftKeypoint>& keys2 = image_features[j].keys;
			const std::vector<float>& descriptors2 = image_features[j].descriptors;
			int num2 = (int)keys2.size();
			if (num2 == 0)
				continue;

			if (progress.is_canceled()) {
				return;
			}

			// If you already have an OpenGL Context, call matcher->VerifyContextGL() instead
			//matcher->CreateContextGL();
			// Liangliang: I already have a OpenGL context. Just use it.
			if (matcher->VerifyContextGL() == SiftGPU::SIFTGPU_NOT_SUPPORTED) {
				LOG(ERROR) << "SiftGPU not supported" << std::endl;
				break;
			}

			// Load the two descriptor sets. The first argument is the slot: 0 or 1.
			matcher->SetDescriptors(0, num1, &descriptors1[0]); //image 1
			matcher->SetDescriptors(1, num2, &descriptors2[0]); //image 2
 
			// The default thresholds of SiftMatchGPU apply (see SiftGPU.h).
			// match_buf[k] is the pair (key index in image i, key index in image j).
            std::vector<std::array<int, 2>> match_buf(num1);
			//use the default thresholds. Check the declaration in SiftGPU.h
			int num_match = matcher->GetSiftMatch(num1, reinterpret_cast<int(*)[2]>(match_buf.data()));
			output << i << "   " << j << std::endl << num_match << std::endl;

			//enumerate all the feature matches
			for (int k = 0; k < num_match; ++k) {
				//How to get the feature matches: 

				// get the index in the sift keys of the image
				int id1 = match_buf[k][0];
				int id2 = match_buf[k][1];
				output << id1 << " " << id2 << " " << std::endl;

			}
			output << std::endl;   // the empty line closes the record

			progress.next();
		}
	}

	// The keys are no longer needed: the match table holds the indices.
	image_features.clear();
}
