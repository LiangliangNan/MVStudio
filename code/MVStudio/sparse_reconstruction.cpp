#include "sparse_reconstruction.h"
#include "project.h"

#include <easy3d/util/file_system.h>
namespace file_system = easy3d::file_system;
#include "sfm/progress.h"
#include <easy3d/util/logging.h>
#include <easy3d/util/stop_watch.h>


SparseReconstruction::SparseReconstruction(Project* proj) 
	: project_(proj)
{
}

SparseReconstruction::~SparseReconstruction() {
}


// Check that the previous step left its files, then run the SfM.
// The three checks are: a valid project, the image list and the match table, and one
// .key file for every image that is not ignored.
bool SparseReconstruction::apply(easy3d::PointCloud* pset /* = nullptr */,
	const std::function<void(const std::string&, const sfm::camera_params_t&)>& on_first_view /* = nullptr */) {
	if (!project_ || !project_->is_valid()) {
		LOG(WARNING) << "invalid project" << std::endl;
		return false;
	}

	const std::string listfocal = project_->sfm_list_file;
	const std::string match_table = project_->sfm_match_table_file;
	if (!file_system::is_file(listfocal) || !file_system::is_file(match_table)) {
		LOG(WARNING) << "please run image matching first" << std::endl;
		return false;
	}

	// Every image that is used needs its key file: <keys>/<name>.key
	const std::vector<ProjectImage>& images = project_->images;
	for (std::size_t i = 0; i < images.size(); ++i) {
		if (images[i].ignored)
			continue;
		const std::string& basename = file_system::base_name(images[i].file);
		std::string key_file = project_->sfm_keys_dir + "/" + basename + ".key";
		if (!file_system::is_file(key_file)) {
			LOG(WARNING) << basename + ".key" << " doesn\'t exist" << std::endl;
			return false;
		}
	}

	easy3d::StopWatch w;
	run_sfm(pset, on_first_view);

	return true;
}



// Copy the paths of the project into the options of the SfM library, then run it.
// The library reads the keys and the matches, and writes the bundle file.
void SparseReconstruction::run_sfm(easy3d::PointCloud* pset,
	const std::function<void(const std::string&, const sfm::camera_params_t&)>& on_first_view) {
	if (!project_ || !project_->is_valid()) {
		LOG(WARNING) << "sparse reconstruction skipped: the project is not valid" << std::endl;
		return;
	}

	LOG(INFO) << "=== sparse reconstruction ===" << std::endl;

	SfmOption option;
	option.list_file = project_->sfm_list_file;
	option.match_table_file = project_->sfm_match_table_file;
	// The bundle file is the result of this step; the dense step reads it.
	option.bundle_output_file = project_->sfm_out_file;
	option.bundle_output_base = project_->sfm_dump_file_base;
	option.output_directory = project_->sfm_output_dir;
	option.image_directory = project_->image_dir;
	option.key_directory = project_->sfm_keys_dir;
	// The recipe of the Bundler README: the focal length is soft-constrained and
	// the radial distortion is estimated. The SfM library holds the distortion
	// terms near zero, as Bundler does, so they cannot run away.
	option.fixed_focal_length = false;    // let the bundle refine the focal length
	option.constrain_focal = true;        // but keep it close to the value of the list file
	option.constrain_focal_weight = 0.0001;   // the weight of that pull, from the Bundler README
	option.estimate_distortion = true;    // two radial terms per camera

	// A viewer moves its view to the camera of an image as soon as the first points exist.
	option.first_view = on_first_view;

	sfm::SfM s(option);
	s.apply(pset);
}

