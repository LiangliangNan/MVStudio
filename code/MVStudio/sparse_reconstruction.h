#ifndef _SPARSE_RECONSTRUCTION_H_
#define _SPARSE_RECONSTRUCTION_H_


#include <string>


class Project;

namespace easy3d { class PointCloud; }

class SparseReconstruction {
public:
	SparseReconstruction(Project* proj);
	virtual ~SparseReconstruction();

	static std::string title() { return "SparseRecon"; }

	bool apply(easy3d::PointCloud* pset = nullptr);

private:
	void run_sfm(easy3d::PointCloud* pset);

private:
	Project*	project_;
} ;



#endif

