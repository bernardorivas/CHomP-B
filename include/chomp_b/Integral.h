// CHomP-B. MIT license. See LICENSE.
#pragma once

#include <chomp_b/Connection.h>
#include <boost/multiprecision/cpp_int.hpp>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

namespace chomp_b {

using IntegerCoefficient = boost::multiprecision::cpp_int;
using SmithFactors = std::vector<IntegerCoefficient>;

struct IntegralHomology {
    // Degree d contains the free rank and nontrivial invariant factors of H_d.
    std::vector<std::size_t> betti;
    std::vector<SmithFactors> torsion;
    // Nonzero Smith entries of the boundary from degree d, including units.
    std::vector<std::size_t> boundary_ranks;
    std::vector<SmithFactors> smith_factors;

    std::vector<std::size_t> betti_mod(std::int64_t prime) const {
        homology_detail::check_prime(prime);
        auto dimensions = betti;
        for (std::size_t d = 0; d < torsion.size(); ++d) {
            for (const auto& factor : torsion[d]) {
                if (factor % prime != 0) continue;
                ++dimensions[d];
                if (d + 1 < dimensions.size()) ++dimensions[d + 1];
            }
        }
        return dimensions;
    }
};

namespace integral_detail {
using Index = std::size_t;
using Integer = IntegerCoefficient;
using Column = std::map<Index, Integer>;
using Matrix = std::map<Index, Column>;
using Matrices = std::vector<Matrix>;
using Sizes = std::vector<Index>;
using Grade = std::int64_t;

inline Matrix unpack(Index rows, Index cols, const ChainEntries::value_type& entries) {
    Matrix matrix;
    for (const auto& term : entries) {
        Index i, j;
        std::int64_t value;
        std::tie(i, j, value) = term;
        if (i >= rows || j >= cols)
            throw std::out_of_range("Integral boundary index outside the given dimensions.");
        if (!value) continue;
        auto& column = matrix[j];
        if ((column[i] += Integer(value)) == 0) {
            column.erase(i);
            if (column.empty()) matrix.erase(j);
        }
    }
    return matrix;
}

inline void add_scaled(Column& dest, const Column& source, const Integer& factor) {
    for (const auto& entry : source)
        if ((dest[entry.first] += factor * entry.second) == 0) dest.erase(entry.first);
}

inline Matrices checked(const Sizes& counts, const ChainEntries& entries,
                        const CellGrades* grades = nullptr) {
    if (entries.size() != counts.size())
        throw std::invalid_argument("Supply one boundary matrix per degree.");
    Matrices boundary(counts.size());
    for (Index d = 0; d < counts.size(); ++d) {
        boundary[d] = unpack(d ? counts[d - 1] : 0, counts[d], entries[d]);
        for (const auto& column : boundary[d]) {
            Column square;
            for (const auto& term : column.second) {
                if (grades && (*grades)[d - 1][term.first] > (*grades)[d][column.first])
                    throw std::invalid_argument("An integral boundary raises the filtration grade.");
                if (d < 2) continue;
                const auto lower = boundary[d - 1].find(term.first);
                if (lower != boundary[d - 1].end())
                    add_scaled(square, lower->second, term.second);
            }
            if (!square.empty())
                throw std::invalid_argument("Boundary squared is nonzero over the integers.");
        }
    }
    return boundary;
}

inline Sizes counts_of(const CellGrades& grades) {
    Sizes counts;
    for (const auto& level : grades) counts.push_back(level.size());
    return counts;
}

inline Integer positive(const Integer& a) {
    return a < 0 ? -a : a;
}

// Insert a positive diagonal entry into a divisibility chain. For positive
// a,b the block diag(a,b) is equivalent over Z to diag(gcd(a,b),lcm(a,b)).
// Store equal factors in runs. After meeting a run of x, the carry is
// gcd(x,value), which already divides every other copy of x in that run.
inline void insert_factor(std::map<Integer, Index>& runs, Integer value) {
    auto position = runs.end();
    while (position != runs.begin()) {
        auto last = std::prev(position);
        if (value % last->first == 0) break;
        if (last->first % value == 0) {
            position = last;
            continue;
        }
        Integer a = last->first, b = value;
        while (b != 0) {
            Integer remainder = a % b;
            a = std::move(b);
            b = std::move(remainder);
        }
        const Integer lcm = (last->first / a) * value;
        ++runs[lcm];
        position = --last->second ? last : runs.erase(last);
        value = std::move(a);
    }
    ++runs[value];
}

// Use sparse column operations to isolate a pivot row. With an isolated
// row, clearing a divisible entry in the pivot column affects no other
// column. A nonzero remainder becomes the next, strictly smaller pivot.
inline SmithFactors diagonalize(Matrix matrix) {
    std::map<Index, std::set<Index>> incident;
    for (const auto& col : matrix)
        for (const auto& term : col.second) incident[term.first].insert(col.first);

    std::map<Integer, Index> runs;
    Index units = 0;
    while (!matrix.empty()) {
        Index j = matrix.begin()->first;
        Index i = matrix.begin()->second.begin()->first;
        for (;;) {
            auto& column = matrix.at(j);
            const Integer pivot = column.at(i);
            const auto& neighbors = incident.at(i);
            if (neighbors.size() > 1) {
                auto it = neighbors.begin();
                if (*it == j) ++it;
                const Index k = *it;
                auto& other = matrix.at(k);
                const Integer quotient = other.at(i) / pivot;
                if (quotient != 0) {
                    for (const auto& term : column) {
                        auto inserted = other.emplace(term.first, 0);
                        if (inserted.second) incident.at(term.first).insert(k);
                        auto& coefficient = inserted.first->second;
                        coefficient -= quotient * term.second;
                        if (coefficient == 0) {
                            other.erase(inserted.first);
                            incident.at(term.first).erase(k);
                        }
                    }
                }
                if (other.empty()) matrix.erase(k);
                else if (other.count(i)) j = k;
                continue;
            }

            bool smaller = false;
            for (auto& term : column) {
                if (term.first == i || term.second % pivot == 0) continue;
                term.second %= pivot;
                i = term.first;
                smaller = true;
                break;
            }
            if (smaller) continue;

            const auto magnitude = positive(pivot);
            if (magnitude == 1) ++units;
            else insert_factor(runs, magnitude);
            for (const auto& term : column) {
                auto row = incident.find(term.first);
                row->second.erase(j);
                if (row->second.empty()) incident.erase(row);
            }
            matrix.erase(j);
            break;
        }
    }
    SmithFactors factors(units, Integer(1));
    for (const auto& run : runs)
        factors.insert(factors.end(), run.second, run.first);
    return factors;
}

inline IntegralHomology compute(const Sizes& counts, Matrices boundary) {
    IntegralHomology result;
    result.betti = counts;
    result.torsion.resize(counts.size());
    result.smith_factors.resize(counts.size());
    result.boundary_ranks.resize(counts.size());
    for (Index d = 1; d < counts.size(); ++d) {
        auto& factors = result.smith_factors[d];
        factors = diagonalize(std::move(boundary[d]));
        const auto rank = factors.size();
        if (rank > result.betti[d - 1] || rank > result.betti[d])
            throw std::logic_error("Inconsistent integral boundary ranks.");
        result.boundary_ranks[d] = rank;
        result.betti[d - 1] -= rank;
        result.betti[d] -= rank;
        // C_{d-1}/im(d_d) maps onto im(d_{d-1}), which is free.
        // Its entire torsion subgroup therefore lies in H_{d-1}.
        for (const auto& factor : factors)
            if (factor > 1) result.torsion[d - 1].push_back(factor);
    }
    return result;
}

} // namespace integral_detail

inline SmithFactors smith_factors(std::size_t rows, std::size_t columns,
                                  const ChainEntries::value_type& entries) {
    return integral_detail::diagonalize(integral_detail::unpack(rows, columns, entries));
}

inline IntegralHomology integral_homology(const std::vector<std::size_t>& counts,
                                          const ChainEntries& boundary) {
    return integral_detail::compute(counts, integral_detail::checked(counts, boundary));
}

// Compute all local groups H_*(F_g,F_{<g}) in one pass through the input.
// Sparse indices can keep their original values within each diagonal block.
inline std::map<std::int64_t, IntegralHomology>
integral_by_grade(const CellGrades& grades, const ChainEntries& entries) {
    namespace z = integral_detail;
    const auto counts = z::counts_of(grades);
    auto boundary = z::checked(counts, entries, &grades);
    std::map<z::Grade, std::pair<z::Sizes, z::Matrices>> blocks;
    for (z::Index d = 0; d < grades.size(); ++d) {
        for (auto g : grades[d]) {
            auto& block = blocks[g];
            if (block.first.empty()) {
                block.first.resize(grades.size());
                block.second.resize(grades.size());
            }
            ++block.first[d];
        }
        for (auto& col : boundary[d]) {
            const auto grade = grades[d][col.first];
            for (auto& term : col.second)
                if (grades[d - 1][term.first] == grade)
                    blocks.at(grade).second[d][col.first].emplace(term.first, std::move(term.second));
        }
    }
    std::map<z::Grade, IntegralHomology> result;
    for (auto& item : blocks)
        result.emplace(item.first, z::compute(item.second.first, std::move(item.second.second)));
    return result;
}

} // namespace chomp_b
