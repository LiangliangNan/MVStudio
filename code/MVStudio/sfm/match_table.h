#ifndef _SFM_MATCH_TABLE_H_
#define _SFM_MATCH_TABLE_H_

#include "keys.h"

#include <cassert>
#include <algorithm>
#include <string>

#include <unordered_map>
#include <unordered_set>


namespace sfm {

	/*
	 * The result of the geometric test of one image pair.
	 *
	 * All matrices are 3 x 3 and row-major, in the coordinate system of the keys.
	 * A matrix maps one image to the other, in the same direction as the stored
	 * matches (from image 1 to image 2).
	 */
	class Transform
	{
	public:
		/* File IO routines */
		// Reads the matrices and the counters of one pair from a text file.
		void read_from_file(const std::string& file);
		// Writes the matrices and the counters of one pair to a text file.
		void write_to_file(const std::string& file);

		/* For object movies */
		// Fundamental matrix, 3 x 3, row-major. A point x in image 1 gives a line
		// F * x in image 2.
		double	fmatrix[9];
		// Essential matrix, 3 x 3, row-major. Same role as fmatrix, but for the
		// normalized (calibrated) coordinates.
		double	ematrix[9];

		/* For homographies */
		// Homography, 3 x 3, row-major. Maps image 1 to image 2; the third
		// coordinate must be divided out after the product.
		double	H[9];
		// Inliers of the model divided by all matches of the pair: [0, 1].
		double	inlier_ratio;
		// Number of matches that agree with the model.
		int		num_inliers;
	};


	/*
	 * The key of one image pair in the match table: the two image indices.
	 * The index of the first image must be smaller than the index of the second.
	 * The class adds a hash function so that the pair can be a key of an
	 * std::unordered_map.
	 */
	class MatchIndex : public std::pair < unsigned long, unsigned long >
	{
	public:
		// Creates the key of the pair (img1, img2).
		MatchIndex(int img1, int img2) : std::pair<unsigned long, unsigned long>(img1, img2) {}

        // [Liangliang]: to be able to use std::unordered_map
        // A simple hash: 1529 is a prime, so pairs stay well mixed.
        struct Hash {
            std::size_t operator()(const MatchIndex& x) const { return x.first * 1529 + x.second; }
        };
	};


	/*
	 * All matches between all images, as an adjacency list.
	 *
	 * For every image i, match_lists_[i] is a sorted list of neighbours. Every
	 * neighbour holds the index of the other image j and the matches of the pair
	 * (i, j). The order by index allows a binary search (std::equal_range), so a
	 * lookup costs O(log n) and not O(n).
	 *
	 * Invariants:
	 *  - a list is sorted by AdjListElem::index;
	 *  - set_match() inserts the empty element of a pair before add_match();
	 *  - add_match() asserts that the pair exists;
	 *  - remove_match() deletes the pair and its matches.
	 */
	class MatchTable
	{
	public:
		// One neighbour in the list of an image: the other image and the matches.
		class AdjListElem {
		public:
			// Compares by image index only, so std::lower_bound and std::equal_range
			// can find an element built from the index alone.
			bool operator < (const AdjListElem &other) const { return index < other.index; }
			// Index of the other image of the pair.
			unsigned int index;
			// Matches of this pair, in the direction from the list owner to index.
			std::vector<KeypointMatch> match_list;
		};
		typedef std::vector<AdjListElem> MatchAdjList;

	public:
		// Creates an empty table. Any call before a resize has no effect (see
		// MatchTable(int)), so use the other constructor in practice.
		MatchTable() { }
		// Creates a table for num_images images; every image starts with no neighbours.
		MatchTable(int num_images);

		// Adds the pair idx with an empty match list. Does nothing when the pair is
		// already there.
		void set_match(MatchIndex idx);
		// Adds one match to the pair idx. The pair must exist first (assert).
		void add_match(MatchIndex idx, KeypointMatch m);

		// Removes the matches of the pair, but keeps the pair itself.
		void clear_match(MatchIndex idx);

		// Removes the pair and all its matches from both sides.
		void remove_match(MatchIndex idx);

		// Returns the number of matches of the pair, or 0 when the pair is absent.
		unsigned int num_of_matches(MatchIndex idx) const;

		// Returns the match list of the pair. The pair must exist (assert).
		std::vector<KeypointMatch>& match_list(MatchIndex idx);
		// Read-only version of match_list(). The pair must exist (assert).
		const std::vector<KeypointMatch>& match_list(MatchIndex idx) const;

		// True when the pair is in the table.
		bool contains(MatchIndex idx) const;

		// Removes all pairs and all matches.
		void remove_all();

		// Returns the number of neighbours of image i.
		unsigned int  num_of_neighbors(unsigned int i);
		// Returns the neighbour list of image i (sorted by index).
		MatchAdjList& neighbors(unsigned int i);

		// Iterator to the first neighbour of image i.
		MatchAdjList::iterator begin(unsigned int i);
		// Iterator past the last neighbour of image i.
		MatchAdjList::iterator end(unsigned int i);

	private:
		// One sorted neighbour list per image; the index in the vector is the image.
		std::vector<MatchAdjList> match_lists_;
	};

}



typedef std::unordered_set<int>		HashSetInt;


namespace sfm {
    // A hash map from an image pair to the transform of that pair.
    class TransformHashMap : public std::unordered_map<sfm::MatchIndex, sfm::Transform, sfm::MatchIndex::Hash> {
    };
}


#endif 
