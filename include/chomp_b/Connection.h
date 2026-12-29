// CHomP-B. MIT license. See LICENSE.
#pragma once

#include <chomp_b/Homology.h>

#include <algorithm>
#include <map>
#include <numeric>

namespace chomp_b {

using CellGrades = std::vector<std::vector<std::int64_t>>;

struct ConnectionMatrix {
    std::int64_t prime;
    std::vector<std::size_t> counts;
    CellGrades grades;
    ChainEntries boundary;
    // Includes grades that have no surviving generators.
    std::map<std::int64_t, std::vector<std::size_t>> betti_by_grade;
};

namespace connection_detail {
using namespace homology_detail;

// Stable grade order makes the last nonzero entry the leading entry,
// first by grade and then by original cell number.
inline CellGrades order_by_grade(const CellGrades& grades, Matrices& boundary) {
    CellGrades sorted(grades.size());
    std::vector<Index> previous;
    for (Index d = 0; d < grades.size(); ++d) {
        const Index count = grades[d].size();
        std::vector<Index> order(count), position(count);
        std::iota(order.begin(), order.end(), Index{0});
        std::stable_sort(order.begin(), order.end(), [&](Index i, Index j) {
            return grades[d][i] < grades[d][j];
        });
        Matrix columns(count);
        for (Index j = 0; j < count; ++j) {
            const auto old = order[j];
            position[old] = j;
            sorted[d].push_back(grades[d][old]);
            columns[j] = std::move(boundary[d][old]);
            for (auto& term : columns[j]) {
                if (grades[d - 1][term.first] > grades[d][old])
                    throw std::invalid_argument("A boundary raises the filtration grade.");
                term.first = previous[term.first];
            }
            std::sort(columns[j].begin(), columns[j].end());
        }
        previous = std::move(position);
        boundary[d] = std::move(columns);
    }
    return sorted;
}

// Reduce all pivot rows, including any that lie below nonpivot entries.
// Each rule has leading coefficient one and only introduces smaller rows.
inline void project(Column& col, const Matrix& rules, Scalar p) {
    Column survivors;
    while (!col.empty()) {
        const Index row = col.back().first;
        if (rules[row].empty()) {
            survivors.push_back(col.back());
            col.pop_back();
        } else {
            add_scaled(col, rules[row], p - col.back().second, p);
        }
    }
    std::reverse(survivors.begin(), survivors.end());
    col = std::move(survivors);
}

} // namespace connection_detail

// Return a strictly grade-decreasing differential for a finite filtration.
// Its generators in grade a form a basis of H_*(F_a, F_{<a}). The
// reduced differential may depend on the choices of pivots and bases.
inline ConnectionMatrix connection_matrix(const CellGrades& grades,
                                           const ChainEntries& entries, std::int64_t p) {
    namespace detail = homology_detail;
    using Index = std::size_t;
    detail::check_prime(p);
    std::vector<Index> counts;
    for (const auto& group : grades) counts.push_back(group.size());
    auto boundary = detail::unpack(counts, entries, p, true);
    detail::validate(boundary, {}, p);
    const auto sorted = connection_detail::order_by_grade(grades, boundary);
    std::vector<std::vector<bool>> removed;
    for (auto n : counts) removed.emplace_back(n, false);

    for (Index d = 1; d < counts.size(); ++d) {
        detail::Matrix rules(counts[d - 1]);
        for (Index j = 0; j < counts[d]; ++j) {
            auto& col = boundary[d][j];
            // In the preceding degree only paired source columns were
            // added to other basis elements. Forget their coordinates.
            col.erase(std::remove_if(col.begin(), col.end(), [&](const auto& term) {
                return removed[d - 1][term.first];
            }), col.end());
            // Replace a paired target by the boundary of its paired
            // source. Equal grades make this change filtration preserving.
            while (!col.empty()) {
                const auto row = col.back().first;
                if (sorted[d - 1][row] < sorted[d][j]) break;
                if (!rules[row].empty()) {
                    detail::add_scaled(col, rules[row], p - col.back().second, p);
                    continue;
                }
                detail::scale(col, detail::inverse(col.back().second, p), p);
                rules[row] = std::move(col);
                removed[d][j] = true;
                break;
            }
        }
        for (Index i = 0; i < rules.size(); ++i)
            if (!rules[i].empty()) removed[d - 1][i] = true;
        for (Index j = 0; j < counts[d]; ++j)
            if (!removed[d][j]) connection_detail::project(boundary[d][j], rules, p);
    }

    ConnectionMatrix result{};
    result.prime = p;
    result.grades.resize(counts.size());
    result.boundary.resize(counts.size());
    std::vector<Index> previous;
    for (Index d = 0; d < counts.size(); ++d) {
        std::vector<Index> position(counts[d], counts[d]);
        for (Index j = 0; j < counts[d]; ++j) {
            const auto grade = sorted[d][j];
            auto& ranks = result.betti_by_grade[grade];
            if (ranks.empty()) ranks.resize(counts.size());
            if (removed[d][j]) continue;
            ++ranks[d];
            position[j] = result.grades[d].size();
            result.grades[d].push_back(grade);
            for (const auto& term : boundary[d][j]) {
                if (removed[d - 1][term.first] || sorted[d - 1][term.first] >= grade)
                    throw std::logic_error("Incomplete filtered cancellation.");
                result.boundary[d].emplace_back(previous[term.first], position[j], term.second);
            }
        }
        result.counts.push_back(result.grades[d].size());
        previous = std::move(position);
    }
    return result;
}

} // namespace chomp_b
