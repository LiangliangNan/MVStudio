#ifndef _SPARSE_RECONSTRUCTION_H_
#define _SPARSE_RECONSTRUCTION_H_


#include <string>


class Project;

namespace easy3d { class PointCloud; }

/*
 * The sparse step of MVStudio: structure from motion.
 *
 * The class reads the keys, the match table and the image list that the matching step
 * wrote, then runs the SfM library. It writes the bundle file, which holds one camera
 * per image and the 3D points, and it fills the point cloud for the viewer.
 *
 * The class holds no state of its own: it needs a valid Project and nothing else.
 */
class SparseReconstruction {
public:
	// project must stay alive while this object is used; the pointer is not owned.
	SparseReconstruction(Project* proj);
	virtual ~SparseReconstruction();

	// The name that the user interface shows for this class.
	static std::string title() { return "SparseRecon"; }

	// Check the inputs, then run the whole SfM. When pset is not null, the class fills it
	// with the 3D points. Returns false when the project is invalid or the inputs of the
	// previous step are missing.
	bool apply(easy3d::PointCloud* pset = nullptr);

private:
	// Set the options of the SfM library from the paths of the project, and run it.
	void run_sfm(easy3d::PointCloud* pset);

private:
	Project*	project_;
} ;



#endif

