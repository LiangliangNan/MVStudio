#ifndef _DENSE_RECONSTRUCTION_H_
#define _DENSE_RECONSTRUCTION_H_


#include <string>


class Project;

namespace easy3d { class PointCloud; }

/*
 * The dense step of MVStudio.
 *
 * The step has two parts. First it converts the bundle file of the sparse step into the
 * inputs of PMVS: one projection matrix per camera, the undistorted images, the
 * visibility file and the option file. Then it runs PMVS, which computes one 3D patch
 * for every image region that several cameras see, and it writes the points into the
 * point cloud of the viewer.
 *
 * The class holds no state of its own: it needs a valid Project and nothing else.
 */
class DenseReconstruction {
public:
	// project must stay alive while this object is used; the pointer is not owned.
	DenseReconstruction(Project* proj);
	virtual ~DenseReconstruction();

	// The name that the user interface shows for this class.
	static std::string title() { return "DenseRecon"; }

	// Convert the bundle file, run PMVS, and fill pset with the points when it is not
	// null. Returns false when the project is invalid or the bundle file is missing.
	bool run_pmvs(easy3d::PointCloud* pset = nullptr);

private:
	// Read the bundle file and write every file that PMVS reads.
	bool convert_bundler_to_pmvs();

private:
	Project* project_;
} ;



#endif

