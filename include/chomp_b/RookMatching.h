// CHomP-B. MIT license. See LICENSE.
#pragma once

#include "Matching.h"
#include "RookGrid.h"

#include <numeric>
#include <utility>

namespace chomp_b {

namespace rook_detail {
struct Geometry {
    using Index = std::size_t;
    Index block;
    std::vector<Index> stride;

    template<class Visit>
    void faces(Index x, Visit visit) const {
        rook_detail::faces(x, block, stride, visit);
    }

    int pivot_sign(Index x, Index y) const {
        const Index axis_bit = (y - x) / block;
        Index lower_bits = (x / block) & (axis_bit - 1);
        int sign = 1;
        while (lower_bits) {
            sign = -sign;
            lower_bits &= lower_bits - 1;
        }
        return sign;
    }
};
} // namespace rook_detail

// Filtered cubical matching on the ordinary part of a padded rook grid.
// Compute faces on demand without constructing the full boundary.
class RookMatching : public Matching<rook_detail::Geometry> {
public:
    RookMatching(const std::vector<Index>& boxes, const std::vector<Grade>& top,
                 Index max_cells = 1000000) {
        rook_detail::Grid grid(boxes, top, max_cells);
        const Index block = grid.block;
        geometry_ = {block, std::move(grid.stride)};
        critical_.resize(boxes.size() + 1);
        grades_.resize(boxes.size() + 1);
        pairs_.resize(boxes.size() + 1);
        mate_.resize(grid.grades.size());
        std::iota(mate_.begin(), mate_.end(), Index{0});
        // Match the lower face at the same corner along successive axes.
        // No directed cycle can increase the corner or decrease the grade.
        // In a cycle, the first axis toggled in axis order would have an
        // unmatched downward edge whose two endpoints were still available
        // at its pass. The algorithm would have matched them.
        for (Index a = 0; a < boxes.size(); ++a) {
            const Index bit = Index{1} << a;
            const Index offset = bit * block;
            for (Index s = 0; s < grid.degree.size(); ++s) {
                if (s & bit) continue;
                for (Index p = 0; p < block; ++p) {
                    const Index x = s * block + p, y = x + offset;
                    if (mate_[x] != x || mate_[y] != y || ((s | bit) & grid.fringe[p])) continue;
                    if (grid.grades[x] == grid.grades[y]) {
                        mate_[x] = y;
                        mate_[y] = x;
                        pairs_[grid.degree[s] + 1].push_back(grid.grades[x]);
                    }
                }
            }
        }
        for (Index s = 0; s < grid.degree.size(); ++s) {
            const Index d = grid.degree[s];
            for (Index p = 0; p < block; ++p) {
                const Index x = s * block + p;
                if (mate_[x] != x || (s & grid.fringe[p])) continue;
                critical_[d].push_back(x);
                grades_[d].push_back(grid.grades[x]);
            }
        }
    }
};

} // namespace chomp_b
