#ifndef SFM_MATCH_TABLE_H
#define SFM_MATCH_TABLE_H

/*
 * The table of feature matches between all images, and the two-view transform
 * that the geometric test stores for each pair.
 */

#include "features.h"

#include <algorithm>
#include <cassert>
#include <unordered_map>
#include <vector>


namespace sfm {

	/* The result of the geometric test of one image pair. */
	struct Transform {
		double	inlier_ratio = 0.0;	// inliers of the model divided by all matches
	};


	/*
	 * The key of one image pair in the match table: the two image indices.
	 * The index of the first image must be smaller than the index of the second.
	 */
	class MatchIndex : public std::pair<unsigned long, unsigned long>
	{
	public:
		MatchIndex(int img1, int img2) : std::pair<unsigned long, unsigned long>(img1, img2) { }

		struct Hash {
			std::size_t operator()(const MatchIndex& x) const { return x.first * 1529 + x.second; }
		};
	};


	/*
	 * All matches between all images, as an adjacency list.
	 *
	 * For every image i, match_lists_[i] is a sorted list of neighbours. Every
	 * neighbour holds the index of the other image j and the matches of the pair
	 * (i, j). The order by index allows a binary search, so a lookup costs O(log n).
	 */
	class MatchTable
	{
	public:
		/* One neighbour in the list of an image: the other image and the matches. */
		class AdjListElem {
		public:
			bool operator < (const AdjListElem &other) const { return index < other.index; }
			unsigned int index = 0;					// index of the other image of the pair
			std::vector<KeypointMatch> match_list;	// matches, from the list owner to index
		};
		typedef std::vector<AdjListElem> MatchAdjList;

	public:
		MatchTable() = default;
		/* Creates a table for num_images images; every image starts with no neighbours. */
		explicit MatchTable(int num_images);

		/* Adds the pair idx with an empty match list. Does nothing when it is there. */
		void set_match(MatchIndex idx);
		/* Adds one match to the pair idx. The pair must exist first (assert). */
		void add_match(MatchIndex idx, KeypointMatch m);
		/* Removes the matches of the pair, but keeps the pair itself. */
		void clear_match(MatchIndex idx);
		/* Removes the pair and all its matches from both sides. */
		void remove_match(MatchIndex idx);

		/* Returns the match list of the pair. The pair must exist (assert). */
		std::vector<KeypointMatch>& match_list(MatchIndex idx);
		const std::vector<KeypointMatch>& match_list(MatchIndex idx) const;

		/* True when the pair is in the table. */
		bool contains(MatchIndex idx) const;

		/* Removes all pairs and all matches. */
		void remove_all();

		unsigned int num_of_neighbors(unsigned int i);
		MatchAdjList& neighbors(unsigned int i);
		MatchAdjList::iterator begin(unsigned int i);
		MatchAdjList::iterator end(unsigned int i);

	private:
		std::vector<MatchAdjList> match_lists_;
	};

	/* A hash map from an image pair to the transform of that pair. */
	class TransformHashMap : public std::unordered_map<MatchIndex, Transform, MatchIndex::Hash> {
	};

}

#endif // SFM_MATCH_TABLE_H
