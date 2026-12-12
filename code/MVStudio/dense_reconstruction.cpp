#include "dense_reconstruction.h"
#include <cstdlib>
#include "project.h"

#include <easy3d/util/file_system.h>
namespace file_system = easy3d::file_system;
#include "sfm/progress.h"
#include <easy3d/util/logging.h>
#include <easy3d/util/stop_watch.h>
#include "sfm/sfm_util.h"

#include <easy3d/core/point_cloud.h>
#include <easy3d/fileio/point_cloud_io.h>
#include "../../3rd_party/cmvs-pmvs/pmvs/findMatch.h"
#include "../../3rd_party/cmvs-pmvs/pmvs/option.h"

#include <algorithm>
#include <cassert>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>



using namespace sfm;

namespace {

// Sends the output of PMVS away from the log while it lives.
//
// PMVS writes a long progress text to std::cout and std::cerr: the option summary, one line
// for every image, the counts of every filter round, and so on. The log keeps the result of
// the step, not that text. The text goes to a buffer instead; if PMVS throws, the end of the
// buffer goes to the log, because it says where the work stopped.
class PmvsOutput {
public:
	PmvsOutput() {
		old_out_ = std::cout.rdbuf(buffer_.rdbuf());
		old_err_ = std::cerr.rdbuf(buffer_.rdbuf());
	}

	~PmvsOutput() {
		std::cerr.rdbuf(old_err_);
		std::cout.rdbuf(old_out_);
	}

	PmvsOutput(const PmvsOutput&) = delete;
	PmvsOutput& operator=(const PmvsOutput&) = delete;

	std::string text() const { return buffer_.str(); }

private:
	std::ostringstream buffer_;
	std::streambuf* old_out_ = nullptr;
	std::streambuf* old_err_ = nullptr;
};


// Copies the reconstructed patches into a point cloud. The color of a patch is
// the average color of the images that see it.
//
// One patch gives one point: its 3D position, its normal, and the mean color of its
// pixels in the images that see it. The colors of PMVS are in 0..255; the viewer wants
// 0..1, so each channel is divided and clamped.
void patches_to_point_cloud(PMVS3::CfindMatch& findMatch, easy3d::PointCloud* pset) {
	// Collect the visible patches of the finest level into m_pos.m_ppatches.
	findMatch.m_pos.collectPatches(1);

	const std::vector<Patch::Ppatch>& patches = findMatch.m_pos.m_ppatches;
	pset->clear();
	pset->resize((unsigned int)patches.size());

	std::vector<easy3d::vec3>& pts = pset->points();
	// The viewer reads the normal and the color from these two properties.
	auto nms = pset->vertex_property<easy3d::vec3>("v:normal");
	auto cls = pset->vertex_property<easy3d::vec3>("v:color");

	for (std::size_t i = 0; i < patches.size(); ++i) {
		const Patch::Cpatch& patch = *patches[i];

		// Average the color of this patch over the images that see it.
		Vec3f colorf(0.0f, 0.0f, 0.0f);
		int denom = 0;
		for (std::size_t j = 0; j < patch.m_images.size(); ++j) {
			const int image = patch.m_images[j];
			colorf += findMatch.m_pss.getColor(patch.m_coord, image, findMatch.m_level);
			++denom;
		}
		if (denom > 0)
			colorf /= static_cast<float>(denom);

		const easy3d::PointCloud::Vertex v(i);
		pts[i] = easy3d::vec3(patch.m_coord[0], patch.m_coord[1], patch.m_coord[2]);
		nms[v] = easy3d::vec3(patch.m_normal[0], patch.m_normal[1], patch.m_normal[2]);
		cls[v] = easy3d::vec3(
			std::min(1.0f, colorf[0] / 255.0f),
			std::min(1.0f, colorf[1] / 255.0f),
			std::min(1.0f, colorf[2] / 255.0f));
	}
}

} // namespace

DenseReconstruction::DenseReconstruction(Project* proj)
: project_(proj)
{
}

DenseReconstruction::~DenseReconstruction() {
}


// Read the bundle file of the sparse step, and write every input that PMVS needs.
//
// The files it writes, all in <project>/pmvs:
//   txt/NNNN.txt     one per camera: the 3x4 projection matrix, "CONTOUR" twice, then
//                    the image size; the camera order is the order of that file
//   list.rd.txt      the images of the cameras that the bundle has, in the same order
//   bundle.rd.out    the same bundle in the input format again
//   vis.dat          the visibility of the points: which cameras see each point
//   pmvs_options.txt the settings of PMVS (level, cell size, threshold, ...)
//   visualize/NNNN.jpg  the undistorted images, numbered like the camera file
//
// The bundle can hold fewer cameras than the list has images: a camera with f = 0 is
// an image that the SfM could not register. Those images are skipped everywhere, and
// the counter of the file names only grows for the cameras that stay.
bool DenseReconstruction::convert_bundler_to_pmvs() {
	if (!project_ || !project_->is_valid()) {
		LOG(WARNING) << "invalid project" << std::endl;
		return false;
	}

	if (!file_system::is_file(project_->sfm_out_file)) {
		LOG(WARNING) << "please run sparse reconstruction first" << std::endl;
		return false;
	}

	// read the list file
	// The list gives the image path of every camera index, in the order of the bundle.
	const std::string& list_file = project_->sfm_list_file;
	std::vector<std::string> images;
	sfm::read_list_file(list_file, images);
	assert(images.size() > 0);

	// read the bundle file
	// Each camera has R, t, the focal length in pixels and the two distortion terms.
	std::vector<camera_params_t> cameras;
	std::vector<point_t> points;
	const std::string& bundle_file = project_->sfm_out_file;
	sfm::read_bundle_file(bundle_file, cameras, points);

	//////////////////////////////////////////////////////////////////////////
	// write camera geometry in the PMVS file format 
	const std::string& pmvs_path = project_->pmvs_dir;
	const std::string& txt_path = project_->pmvs_txt_dir;
	sfm::write_pmvs(pmvs_path, txt_path, list_file, bundle_file, project_->pmvs_option_file, images, cameras);

	//////////////////////////////////////////////////////////////////////////

	// write new files
	// list.rd.txt: the image paths of the registered cameras only.
	std::string rd_list_file = pmvs_path + "/list.rd.txt";
	std::ofstream output(rd_list_file.c_str());
	if (output.fail()) {
		LOG(WARNING) << "could not open file: \'" << rd_list_file << "\'" << std::endl;
		return false;
	}
	for (int i = 0; i < images.size(); i++) {
		if (cameras[i].f == 0.0)
			continue;
		output << images[i] << std::endl;
	}


	// bundle.rd.out: the bundle in the text format that the other tools read.
	std::string rd_bundle_file = pmvs_path + "/bundle.rd.out";
	sfm::write_bundle_file(rd_bundle_file, cameras, points);

	//////////////////////////////////////////////////////////////////////////
	// write vis.dat file
	// PMVS uses the visibility to seed its patches with good points.
	const std::string& vis_file = project_->pmvs_vis_data_file;
	write_vis_file(vis_file, cameras, points);

	//////////////////////////////////////////////////////////////////////////

	//undistort images

	LOG(DETAIL) << "undistorting images..." << std::endl;

	// PMVS expects pinhole images: each image is resampled with the inverse distortion
	// of its camera, and the focal length alone describes the result.
	const std::string& visualize_path = project_->pmvs_visualize_dir;
	int count = 0;

	ProgressLogger progress(images.size());
	for (int i = 0; i < images.size(); i++) {
		if (cameras[i].f == 0.0)
			continue;

		// The name is the running number of the camera, not the index of the image:
		// txt/0000.txt and visualize/0000.jpg belong to the same camera.
		std::ostringstream string_stream;
		string_stream << visualize_path << "/" << std::setfill('0') << std::setw(4) << count << ".jpg";
		std::string out = string_stream.str();
		sfm::undistort_image(images[i], cameras[i], out);

		++ count;
		progress.next();
	}

	LOG(DETAIL) << "undistorting images done" << std::endl;

	return true;
}


// Convert the bundle file, then run PMVS on the converted files.
// The patches go into pset when it is not null, and into <pmvs>/models/dense.ply.
bool DenseReconstruction::run_pmvs(easy3d::PointCloud* pset) {
	if (!project_ || !project_->is_valid()) {
		LOG(WARNING) << "dense reconstruction skipped: the project is not valid" << std::endl;
		return false;
	}

	LOG(INFO) << "=== dense reconstruction ===" << std::endl;

	if (convert_bundler_to_pmvs()) {
		LOG(INFO) << "running PMVS..." << std::endl;
		easy3d::StopWatch w;

		PMVS3::Soption option;
		// PMVS prepends the prefix to the option and model file names.
		option.init(project_->pmvs_dir + "/",
			file_system::simple_name(project_->pmvs_option_file));

		// PMVS shuffles its seeds with rand(). Reset the state so the cloud repeats.
		srand(1);

		PMVS3::CfindMatch findMatch;
		findMatch.init(option);

		// The progress text of PMVS does not go to the log; a failure does.
		bool pmvs_ok = true;
		std::string pmvs_error;
		std::string pmvs_text;
		{
			PmvsOutput output;
			try {
				findMatch.run();
			}
			catch (const std::exception& e) {
				pmvs_ok = false;
				pmvs_error = e.what();
				pmvs_text = output.text();
			}
		}

		if (!pmvs_ok) {
			LOG(ERROR) << "PMVS failed: " << pmvs_error << std::endl;

			// The end of the text says where PMVS stopped. The old lines are not needed.
			std::istringstream lines(pmvs_text);
			std::vector<std::string> kept;
			std::string line;
			while (std::getline(lines, line)) {
				if (!line.empty())
					kept.push_back(line);
			}
			const std::size_t first = kept.size() > 20 ? kept.size() - 20 : 0;
			for (std::size_t i = first; i < kept.size(); ++i)
				LOG(ERROR) << kept[i] << std::endl;
			return false;
		}

		LOG(INFO) << "PMVS finished in " << w.elapsed_seconds() << " seconds" << std::endl;

		LOG(DETAIL) << "saving results..." << std::endl;
		w.start();
		//Liangliang: change if you want to save intermediate results 
		bool export_patch = true;
		bool export_pSet = true;
		// Fill the cloud before write(): write() changes the image indices of the patches.
		if (pset)
			patches_to_point_cloud(findMatch, pset);

		// Write dense.patch (the patches), dense.pset (the point set) and dense.ply. The write
		// prints a few lines of its own; they are not part of the log.
		{
			PmvsOutput output;
			findMatch.write(project_->pmvs_models_dir + "/dense", false, export_patch, export_pSet);
		}
        LOG(DETAIL) << "MVS intermediate results saved to: " << project_->pmvs_models_dir << std::endl;
		
		// Save the same cloud as a PLY file, with normals and colors, for other programs.
		std::string ply_file = project_->pmvs_models_dir + "/dense.ply";
		if (pset)
			easy3d::PointCloudIO::save(ply_file, pset);
		LOG(INFO) << "results saved in " << w.elapsed_seconds() << " seconds" << std::endl;
	}

	return true;
}
