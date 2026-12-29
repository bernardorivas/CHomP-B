// CHomP-B. MIT license. See LICENSE.
#pragma once

#include <chomp_b/Integral.h>
#include <chomp_b/RookMatching.h>

#include <iterator>
#include <numeric>

namespace chomp_b {

namespace integral_detail {
inline void restore_units(IntegralHomology& result, Index d, Index n) {
    result.boundary_ranks[d] += n;
    auto& factors = result.smith_factors[d];
    factors.insert(factors.begin(), n, IntegerCoefficient(1));
}
} // namespace integral_detail

// Cancel only unit incidences between equal grades, keeping the remaining
// differential over Z. A grade can still have a nonzero internal boundary.
class IntegralFiltration {
    using Grade = std::int64_t;
    using Index = std::size_t;
    using Matrix = integral_detail::Matrix;
    using Column = integral_detail::Column;
    CellGrades grades_;
    integral_detail::Matrices boundary_;
    // units_[d] records the grades of all canceled d -> d-1 pairs.
    CellGrades units_;
    std::vector<Grade> levels_, active_;

    static void project(Column& col, const Matrix& rules) {
        // All terms introduced by a rule lie strictly below its pivot.
        // The iterator past the current term therefore remains valid.
        auto end = col.end();
        while (end != col.begin()) {
            const auto current = std::prev(end);
            const auto rule = rules.find(current->first);
            if (rule == rules.end()) end = current;
            else integral_detail::add_scaled(col, rule->second, -current->second);
        }
    }

    void reduce(const CellGrades& grades, integral_detail::Matrices original) {
        namespace z = integral_detail;
        const auto counts = z::counts_of(grades);
        std::set<Grade> levels, active;
        std::vector<std::vector<bool>> removed;
        z::Sizes previous;
        for (Index d = 0; d < counts.size(); ++d) {
            levels.insert(grades[d].begin(), grades[d].end());
            levels.insert(units_[d].begin(), units_[d].end());
            removed.emplace_back(counts[d], false);
            z::Sizes order(counts[d]), position(counts[d]);
            std::iota(order.begin(), order.end(), Index{0});
            std::stable_sort(order.begin(), order.end(), [&](Index a, Index b) {
                return grades[d][a] < grades[d][b];
            });
            Matrix rules;
            for (Index j = 0; j < counts[d]; ++j) {
                const auto old = order[j];
                position[old] = j;
                const auto g = grades[d][old];
                grades_[d][j] = g;
                const auto source = original[d].find(old);
                if (source == original[d].end()) continue;
                Column col;
                for (auto& term : source->second) {
                    const auto i = previous[term.first];
                    // The canceled source coordinates from degree d-1 can
                    // be dropped in the quotient by those contractible pairs.
                    if (!removed[d - 1][i]) col.emplace(i, std::move(term.second));
                }
                original[d].erase(source);
                while (!col.empty()) {
                    const auto i = col.rbegin()->first;
                    if (grades_[d - 1][i] < g) break;
                    const auto rule = rules.find(i);
                    if (rule != rules.end()) {
                        z::add_scaled(col, rule->second, -col.rbegin()->second);
                        continue;
                    }
                    if (z::positive(col.rbegin()->second) != 1) break;
                    if (col.rbegin()->second < 0)
                        for (auto& term : col) term.second = -term.second;
                    rules.emplace(i, std::move(col));
                    removed[d][j] = true;
                    units_[d].push_back(g);
                    break;
                }
                if (!removed[d][j] && !col.empty()) boundary_[d].emplace(j, std::move(col));
            }
            for (const auto& rule : rules) removed[d - 1][rule.first] = true;
            for (auto& column : boundary_[d]) project(column.second, rules);
            previous = std::move(position);
            auto& units = units_[d];
            if (!std::is_sorted(units.begin(), units.end()))
                std::sort(units.begin(), units.end());
        }

        // Compact surviving rows and columns after both adjacent degrees
        // have been processed. Preserve the stable ordering within each grade.
        for (Index d = 0; d < counts.size(); ++d) {
            z::Sizes position(counts[d], counts[d]);
            Index next = 0;
            for (Index j = 0; j < counts[d]; ++j) {
                if (removed[d][j]) continue;
                position[j] = next;
                grades_[d][next++] = grades_[d][j];
            }
            grades_[d].resize(next);
            active.insert(grades_[d].begin(), grades_[d].end());
            Matrix compact;
            for (auto& col : boundary_[d]) {
                if (removed[d][col.first] || col.second.empty()) continue;
                auto& reduced = compact[position[col.first]];
                for (auto& term : col.second) {
                    if (removed[d - 1][term.first])
                        throw std::logic_error("Unresolved integral cancellation.");
                    reduced.emplace(previous[term.first], std::move(term.second));
                }
            }
            boundary_[d] = std::move(compact);
            previous = std::move(position);
        }
        levels_.assign(levels.begin(), levels.end());
        active_.assign(active.begin(), active.end());
    }

public:
    IntegralFiltration(const CellGrades& grades, const ChainEntries& entries)
        : grades_(grades), boundary_(grades.size()), units_(grades.size()) {
        namespace z = integral_detail;
        reduce(grades, z::checked(z::counts_of(grades), entries, &grades));
    }

    // Keep exact coefficients throughout. Each matched pair is a unit
    // summand of its own grade, even if that grade has no critical cells.
    template<class Geometry>
    explicit IntegralFiltration(const Matching<Geometry>& matching)
        : grades_(matching.grades()), boundary_(grades_.size()), units_(matching.pair_grades()) {
        integral_detail::Matrices original(grades_.size());
        matching.template differential<IntegerCoefficient>(
            [&](Index d, Index row, Index col, const IntegerCoefficient& value) {
                original[d][col].emplace(row, value);
            });
        reduce(matching.grades(), std::move(original));
    }

    const std::vector<Grade>& levels() const { return levels_; }
    const std::vector<Grade>& active_grades() const { return active_; }
    const CellGrades& grades() const { return grades_; }
    const integral_detail::Matrices& boundary_columns() const { return boundary_; }

    // H_*(F_upper,F_{<lower}) for inclusive bounds. The omitted unit pairs
    // contribute no homology. Restore their ones to report the Smith factors
    // and ranks of the original interval matrices as well.
    IntegralHomology interval(Grade lower, Grade upper) const {
        namespace z = integral_detail;
        if (lower > upper) throw std::invalid_argument("Reversed filtration interval.");
        z::Sizes counts(grades_.size());
        z::Matrices boundary(grades_.size());
        Index previous_begin = 0;
        for (Index d = 0; d < grades_.size(); ++d) {
            const auto& row = grades_[d];
            auto first = std::lower_bound(row.begin(), row.end(), lower);
            auto last = std::upper_bound(first, row.end(), upper);
            const auto begin = static_cast<Index>(first - row.begin());
            const auto end = static_cast<Index>(last - row.begin());
            counts[d] = end - begin;
            const auto& matrix = boundary_[d];
            for (auto col = matrix.lower_bound(begin); col != matrix.end() && col->first < end; ++col) {
                // All faces are already at or below the upper grade.
                const auto& terms = col->second;
                auto retained = terms.lower_bound(previous_begin);
                if (retained != terms.end())
                    boundary[d].emplace(col->first, Column(retained, terms.end()));
            }
            previous_begin = begin;
        }
        auto result = z::compute(counts, std::move(boundary));
        for (Index d = 1; d < grades_.size(); ++d) {
            const auto& units = units_[d];
            const auto first = std::lower_bound(units.begin(), units.end(), lower);
            const auto last = std::upper_bound(first, units.end(), upper);
            const auto n = static_cast<Index>(last - first);
            z::restore_units(result, d, n);
        }
        return result;
    }
};

// Only same-grade entries survive in the local quotients. Group the
// critical cells once, keeping even grades with no surviving cells.
template<class Geometry>
inline std::map<std::int64_t, IntegralHomology> integral_by_grade(const Matching<Geometry>& matching) {
    namespace z = integral_detail;
    const auto& grades = matching.grades();
    const auto& pairs = matching.pair_grades();
    struct Block {
        z::Sizes counts, units;
        z::Matrices boundary;
    };
    std::map<z::Grade, Block> blocks;
    auto block = [&](z::Grade g) -> Block& {
        auto& item = blocks[g];
        if (item.counts.empty()) {
            item.counts.resize(grades.size());
            item.units.resize(grades.size());
            item.boundary.resize(grades.size());
        }
        return item;
    };
    for (z::Index d = 0; d < grades.size(); ++d) {
        for (auto g : grades[d]) ++block(g).counts[d];
        for (auto g : pairs[d]) ++block(g).units[d];
    }
    matching.template differential<IntegerCoefficient>(
        [&](z::Index d, z::Index row, z::Index col, const IntegerCoefficient& value) {
            const auto g = grades[d][col];
            if (grades[d - 1][row] == g)
                blocks.at(g).boundary[d][col].emplace(row, value);
        });

    std::map<z::Grade, IntegralHomology> result;
    for (auto& item : blocks) {
        auto& group = item.second;
        auto h = z::compute(group.counts, std::move(group.boundary));
        for (z::Index d = 1; d < grades.size(); ++d)
            z::restore_units(h, d, group.units[d]);
        result.emplace(item.first, std::move(h));
    }
    return result;
}

} // namespace chomp_b
