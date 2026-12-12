#include "match_table.h"


namespace sfm {

		/*
		 * Creates one empty neighbour list per image. The number of images never
		 * changes after this call, so the vector is not resized again.
		 */
		MatchTable::MatchTable(int num_images) {
			match_lists_.resize(num_images);
		}

		/*
		 * Inserts an empty element for the pair idx.
		 * std::lower_bound finds the position that keeps the list sorted by image
		 * index, and insert puts the element there. The list stays sorted, so the
		 * binary searches of the other methods work.
		 */
		void MatchTable::set_match(MatchIndex idx) {
			if (contains(idx))
				return;  // already set

			/* Using vector */
			AdjListElem e;
			e.index = idx.second;
			MatchAdjList &l = match_lists_[idx.first];
			MatchAdjList::iterator p = std::lower_bound(l.begin(), l.end(), e);
			l.insert(p, e);
		}

		/*
		 * Appends one match to the pair idx. The assert catches the common error of
		 * adding a match before set_match(); in a release build the assert is gone and
		 * the behaviour is undefined, so the caller must call set_match() first.
		 */
		void MatchTable::add_match(MatchIndex idx, KeypointMatch m) {
			assert(contains(idx));
			match_list(idx).push_back(m);
		}

		/*
		 * Empties the match list of a pair and keeps the pair in the table. This is
		 * used to free the matches of a pair that the reconstruction rejected, but
		 * whose geometric test result is still useful.
		 */
		void MatchTable::clear_match(MatchIndex idx) { // but don't erase!
			if (contains(idx)) {
				match_list(idx).clear();
			}
		}

		/*
		 * Removes the pair completely: the matches, then the neighbour element.
		 * std::equal_range returns the one element with this index (the list has no
		 * duplicates), and erase removes it.
		 */
		void MatchTable::remove_match(MatchIndex idx) {
			if (contains(idx)) {
				std::vector<KeypointMatch> &list = match_list(idx);
				list.clear();

				// Remove the neighbor
				AdjListElem e;
				e.index = idx.second;
				MatchAdjList &l = match_lists_[idx.first];
				std::pair<MatchAdjList::iterator, MatchAdjList::iterator> p = 
					std::equal_range(l.begin(), l.end(), e);
				assert(p.first != p.second); // l.end());
				l.erase(p.first, p.second);
			}
		}

		/* Returns the number of matches of a pair, or 0 when the pair is absent. */
		unsigned int MatchTable::num_of_matches(MatchIndex idx) const {
			if (!contains(idx))
				return 0;

			return (unsigned int)match_list(idx).size();
		}

		/*
		 * Returns the match list of a pair. The assert fails when the pair is not in
		 * the table, because the iterator would then point to a wrong element.
		 */
		std::vector<KeypointMatch>& MatchTable::match_list(MatchIndex idx) {
			AdjListElem e;
			e.index = idx.second;
			MatchAdjList &l = match_lists_[idx.first];
			std::pair<MatchAdjList::iterator, MatchAdjList::iterator> p = 
				std::equal_range(l.begin(), l.end(), e);
			assert(p.first != p.second); // l.end());

			return (p.first)->match_list;
		}

		/* Read-only version of match_list(); same precondition. */
		const std::vector<KeypointMatch>& MatchTable::match_list(MatchIndex idx) const {
			AdjListElem e;
			e.index = idx.second;
			const MatchAdjList &l = match_lists_[idx.first];
			std::pair<MatchAdjList::const_iterator, MatchAdjList::const_iterator> p = 
				std::equal_range(l.begin(), l.end(), e);
			assert(p.first != p.second); // l.end());

			return (p.first)->match_list;
		}

		/*
		 * True when the pair is in the table.
		 * The index is not checked against the number of images here, so a wrong index
		 * reads outside the vector. The callers pass valid image indices.
		 */
		bool MatchTable::contains(MatchIndex idx) const {
			AdjListElem e;
			e.index = idx.second;
			const MatchAdjList &l = match_lists_[idx.first];
			std::pair<MatchAdjList::const_iterator, MatchAdjList::const_iterator> p = 
				std::equal_range(l.begin(), l.end(), e);
			return (p.first != p.second); // l.end());
		}

		/* Empties every neighbour list. The number of images does not change. */
		void MatchTable::remove_all() {
			for (std::size_t i = 0; i < match_lists_.size(); i++) {
				match_lists_[i].clear();
			}
		}

		/* Returns the number of images that share matches with image i. */
		unsigned int MatchTable::num_of_neighbors(unsigned int i) {
			return (unsigned int)match_lists_[i].size();
		}

		/* Returns the neighbour list of image i, sorted by image index. */
		MatchTable::MatchAdjList& MatchTable::neighbors(unsigned int i) {
			return match_lists_[i];
		}

		/* Iterator to the first neighbour of image i, for a range-for loop. */
		MatchTable::MatchAdjList::iterator MatchTable::begin(unsigned int i) {
			return match_lists_[i].begin();
		}

		/* Iterator past the last neighbour of image i, for a range-for loop. */
		MatchTable::MatchAdjList::iterator MatchTable::end(unsigned int i) {
			return match_lists_[i].end();
		}

}

