// CHomP-B. MIT license. See LICENSE.
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace chomp_b {
namespace rook_detail {

// Internal IDs are extent mask times block plus flattened lower corner.
// Within a fixed degree this preserves PyCHomP's ordering of shapes.
struct Grid {
    using Index = std::size_t;
    using Grade = std::int64_t;
    Index block = 1;
    std::vector<Index> stride, degree, fringe;
    std::vector<Grade> grades;

    Grid(const std::vector<Index>& boxes, const std::vector<Grade>& top, Index limit) {
        if (boxes.empty()) throw std::invalid_argument("Expected a positive grid dimension.");
        Index count = 1;
        for (Index width : boxes) {
            if (width < 4 || width % 2)
                throw std::invalid_argument("Expected even padded widths of at least four.");
            if (width > (std::numeric_limits<Index>::max)() / count / 2)
                throw std::overflow_error("Padded cell count overflows size_t.");
            stride.push_back(block);
            count *= 2 * width;
            block *= width;
        }
        if (top.size() != block)
            throw std::invalid_argument("Expected one grade per padded top cell.");
        if (count > limit || count > grades.max_size() || count > fringe.max_size())
            throw std::length_error("Padded cell count exceeds the limit.");

        // A cell is on the right fringe when its extent intersects this mask.
        fringe.resize(block);
        for (Index d = 0; d < boxes.size(); ++d) {
            const Index jump = stride[d] * boxes[d];
            for (Index end = jump; end <= block; end += jump)
                for (Index p = end - stride[d]; p < end; ++p)
                    fringe[p] |= Index{1} << d;
        }
        const Index shapes = count / block;
        degree.resize(shapes);
        for (Index s = 1; s < shapes; ++s) degree[s] = degree[s >> 1] + (s & 1);

        // Extend before deleting the fringe. Along any collapsed axis the two
        // cofaces cover the top star. The left offset borrows across coordinate
        // boundaries, wrapping only at the start of the entire flattened block.
        grades.resize(count);
        std::copy(top.begin(), top.end(), grades.end() - block);
        for (Index s = shapes - 1; s-- > 0;) {
            Index axis = 0;
            while (s & (Index{1} << axis)) ++axis;
            const Index delta = stride[axis];
            const auto* parent = grades.data() + (s | (Index{1} << axis)) * block;
            auto* child = grades.data() + s * block;
            for (Index p = 0; p < delta; ++p)
                child[p] = std::min(parent[p], parent[block - delta + p]);
            for (Index p = delta; p < block; ++p)
                child[p] = std::min(parent[p], parent[p - delta]);
        }
    }
};

// The lower and upper faces have opposite signs. Only call this on ordinary
// cells, whose upper faces never require a wrap.
template<class Visit>
inline void faces(std::size_t x, std::size_t block, const std::vector<std::size_t>& stride,
                  Visit visit) {
    std::size_t mask = x / block;
    int sign = 1;
    for (std::size_t a = 0; mask; ++a, mask >>= 1) {
        if (!(mask & 1)) continue;
        const auto lower = x - (block << a);
        visit(lower, sign);
        visit(lower + stride[a], -sign);
        sign = -sign;
    }
}

} // namespace rook_detail
} // namespace chomp_b
