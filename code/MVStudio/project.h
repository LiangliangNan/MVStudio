#ifndef _DIRECTORIES_H
#define _DIRECTORIES_H


#include <easy3d/util/file_system.h>
namespace file_system = easy3d::file_system;
#include "sfm/sfm.h"

#include <string>
#include <vector>


/*
 * The project of MVStudio.
 *
 * A project is one dataset: one file, one folder of images and the folders that the
 * reconstruction steps fill. It does not hold any data of the reconstruction; it only
 * holds the paths and the list of images. The other classes ask it where to read and
 * where to write.
 *
 * Folder layout, relative to the folder of the project file:
 *
 *   <project>/               the images are here by default
 *   <project>/keys/          list_focal.txt, match_table.txt and the .key files
 *   <project>/sfm/           bundle.out and the intermediate bundle files
 *   <project>/pmvs/          the inputs and the outputs of PMVS
 *   <project>/pmvs/txt/      one text file per camera, with the projection matrix
 *   <project>/pmvs/visualize/ the undistorted images that PMVS reads
 *   <project>/pmvs/models/   dense.ply and the intermediate patch files
 *
 * The project file itself is a small text file, see save() in project.cpp.
 */

// One image of the project.
struct ProjectImage {
	std::string	file;      // full path of the image file
	bool		ignored;   // true: the reconstruction steps skip this image
};


class Project
{
public:
	Project() {}
	~Project() {}

	// The name that the user interface shows for this class.
	static std::string title() { return "Project"; }

	// --------------- create -------------------
	// Create a project from a folder of images, and save the project file.
	// Returns false when the folder holds fewer than three jpg images, or when the
	// project file cannot be written.
	bool create(const std::string& proj_file, const std::string& img_dir);

	// Create an empty project (without images), and save the project file.
	bool create(const std::string& proj_file);
	// Set the images from a folder. The existing list is replaced.
	// Returns false when the folder holds fewer than three jpg images.
	bool add_images(const std::string& img_dir);

	// Set or clear the ignored flag of one image. The path must match images[i].file.
	void set_ignore_image(const std::string& image, bool ign);

	// --------------- read / write -------------------
	// Read a project file. It also creates the folders of the project when they are
	// missing. Returns false when the file cannot be opened.
	bool load(const std::string& file);
	// Write the project file. Returns false when the file cannot be created.
	bool save(const std::string& file) const;

	// ------------------------------------------------
	// Create the missing folders, then check that the folder of the images exists and
	// that at least three images are present. An image that is not on disk is marked
	// as ignored. Returns false when a folder cannot be created or the list is too short.
	bool is_valid();

public:
	std::string  image_dir;    // folder of the images
	std::string  project_dir;  // folder of the project file; all other paths start here

	std::vector<ProjectImage> images;   // the images, in the order of the project file

	// sfm
	std::string  sfm_keys_dir;          // <project>/keys
	std::string  sfm_output_dir;        // <project>/sfm
	std::string  sfm_list_file;         // <project>/keys/list_focal.txt
	std::string  sfm_match_table_file;  // <project>/keys/match_table.txt
	std::string  sfm_out_file;          // <project>/sfm/bundle.out
	std::string  sfm_dump_file_base;    // prefix of the intermediate bundle files

	// pmvs
	std::string  pmvs_dir;              // <project>/pmvs
	std::string  pmvs_models_dir;       // <project>/pmvs/models
	std::string  pmvs_txt_dir;          // <project>/pmvs/txt
	std::string  pmvs_visualize_dir;    // <project>/pmvs/visualize
	std::string  pmvs_vis_data_file;    // <project>/pmvs/vis.dat
	std::string  pmvs_option_file;      // <project>/pmvs/pmvs_options.txt
	// false: the dense step works at full resolution (the default).
	// true: it works at half resolution, which is about four times faster and gives
	// coarser points (the 'level 1' setting of PMVS).
	bool         pmvs_half_resolution = false;

private:
	// Build every path from project_dir, and create the folders that are missing.
	void initialize();
};


#endif
