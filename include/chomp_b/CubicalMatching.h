// CHomP-B. MIT license. See LICENSE.
#pragma once

#include "Cubical.h"
#include "Matching.h"

#include <algorithm>
#include <limits>
#include <numeric>

namespace chomp_b {

// Retain only faces present in the relative basis. Global IDs concatenate
// the degree-local order of CubicalPair. No references to the input survive.
struct PairGeometry {
    using Index = std::size_t;
    using Face = std::pair<Index, int>;
    std::vector<std::vector<Face>> columns;

    template<class Visit>
    void faces(Index x, Visit visit) const {
        for (const auto& face : columns[x]) visit(face.first, face.second);
    }

    int pivot_sign(Index x, Index y) const {
        for (const auto& face : columns[y])
            if (face.first == x) return face.second;
        throw std::logic_error("Missing matched incidence.");
    }
};

class CubicalMatching : public Matching<PairGeometry> {
    void build(const CubicalPair& pair, const CellGrades* input) {
        const Index degrees = pair.cells.size();
        if (!degrees || pair.counts.size() != degrees || pair.boundary.size() != degrees ||
            (input && input->size() != degrees) || !pair.boundary[0].empty())
            throw std::invalid_argument("Inconsistent cubical degrees.");
        const auto mask = cubical_detail::full_extent(degrees - 1);
        std::vector<Index> first(degrees + 1);
        for (Index d = 0; d < degrees; ++d) {
            const auto& cells = pair.cells[d];
            if (cells.size() != pair.counts[d] || (input && (*input)[d].size() != cells.size()))
                throw std::invalid_argument("Inconsistent cubical cell counts.");
            for (Index i = 0; i < cells.size(); ++i) {
                if (cubical_detail::validate(cells[i], degrees - 1, mask) != d ||
                    (i && !(cells[i - 1] < cells[i])))
                    throw std::invalid_argument("Expected distinct sorted cubical keys of the given degree.");
            }
            // Matching uses a second range of IDs for stack markers.
            if (cells.size() > (std::numeric_limits<Index>::max)() / 2 - first[d])
                throw std::overflow_error("Too many cubical cells.");
            first[d + 1] = first[d] + cells.size();
        }
        const Index count = first.back();
        geometry_.columns.resize(count);
        std::vector<Grade> grade(count);
        if (input) {
            Index i = 0;
            for (const auto& row : *input)
                for (Grade g : row) grade[i++] = g;
        }

        // The supplied incidences may be in any order. Check them against
        // the signed faces of the retained basis, including missing faces.
        using Face = PairGeometry::Face;
        std::vector<std::vector<std::pair<Index, Index>>> candidates(degrees - 1);
        bool omitted = false;
        for (Index d = 1; d < degrees; ++d) {
            const auto& lower = pair.cells[d - 1];
            for (const auto& term : pair.boundary[d]) {
                const auto i = std::get<0>(term), j = std::get<1>(term);
                const auto sign = std::get<2>(term);
                if (i >= lower.size() || j >= pair.counts[d] || (sign != 1 && sign != -1))
                    throw std::invalid_argument("Invalid cubical incidence.");
                geometry_.columns[first[d] + j].emplace_back(first[d - 1] + i, static_cast<int>(sign));
            }
            std::vector<Face> expected;
            for (Index j = 0; j < pair.counts[d]; ++j) {
                const auto& cell = pair.cells[d][j];
                const Index y = first[d] + j;
                expected.clear();
                cubical_detail::faces(cell, [&](const CubicalCell& face, std::int64_t sign) {
                    const auto it = std::lower_bound(lower.begin(), lower.end(), face);
                    if (it == lower.end() || !(*it == face)) {
                        omitted = true;
                        return;
                    }
                    const Index x = first[d - 1] + static_cast<Index>(it - lower.begin());
                    if (grade[x] > grade[y])
                        throw std::invalid_argument("A cubical boundary raises the grade.");
                    expected.emplace_back(x, static_cast<int>(sign));
                    if (grade[x] != grade[y] || face.lower != cell.lower) return;
                    auto bit = cell.extent ^ face.extent;
                    Index axis = 0;
                    while ((bit >>= 1) != 0) ++axis;
                    candidates[axis].emplace_back(x, y);
                });
                auto& column = geometry_.columns[y];
                std::sort(column.begin(), column.end());
                std::sort(expected.begin(), expected.end());
                if (column != expected)
                    throw std::invalid_argument("Cubical boundary disagrees with the signed faces.");
            }
        }
        // A complete closure already has boundary square zero. An omitted
        // face can break that identity in a hand-built relative basis.
        if (omitted) {
            for (Index y = first[2]; y < count; ++y) {
                std::map<Index, int> square;
                for (const auto& face : geometry_.columns[y])
                    for (const auto& subface : geometry_.columns[face.first])
                        square[subface.first] += face.second * subface.second;
                for (const auto& term : square)
                    if (term.second) throw std::invalid_argument("Cubical boundary squared is nonzero.");
            }
        }

        critical_.resize(degrees);
        grades_.resize(degrees);
        pairs_.resize(degrees);
        mate_.resize(count);
        std::iota(mate_.begin(), mate_.end(), Index{0});
        // At a fixed corner and axis, the candidates are disjoint. A
        // directed cycle would preserve corner and grade. Its first axis
        // in pass order would then have an unmatched edge between two
        // cells still available in that pass, which is impossible.
        for (const auto& axis : candidates)
            for (const auto& edge : axis) {
                const Index x = edge.first, y = edge.second;
                if (mate_[x] != x || mate_[y] != y) continue;
                mate_[x] = y;
                mate_[y] = x;
                const auto d = std::upper_bound(first.begin(), first.end(), y) - first.begin() - 1;
                pairs_[static_cast<Index>(d)].push_back(grade[y]);
            }
        for (Index d = 0; d < degrees; ++d)
            for (Index x = first[d]; x < first[d + 1]; ++x)
                if (mate_[x] == x) {
                    critical_[d].push_back(x);
                    grades_[d].push_back(grade[x]);
                }
    }

public:
    // Hand-built pairs must represent a valid quotient of cubical
    // subcomplexes. These checks validate the retained chain complex
    // without enumerating the closure of omitted relative cells.
    explicit CubicalMatching(const CubicalPair& pair) { build(pair, nullptr); }
    CubicalMatching(const CubicalPair& pair, const CellGrades& grades) { build(pair, &grades); }
};

} // namespace chomp_b
