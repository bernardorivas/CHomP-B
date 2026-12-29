// CHomP-B. MIT license. See LICENSE.
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <map>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

namespace chomp_b {

// Per-degree integer triplets (row, column, coefficient). Entries with
// repeated coordinates add. The degree-zero boundary has no rows.
using ChainEntries = std::vector<std::vector<
    std::tuple<std::size_t, std::size_t, std::int64_t>>>;
using SparseChain = std::vector<std::pair<std::size_t, std::int64_t>>;
using ChainColumns = std::vector<SparseChain>;

struct Homology {
    std::int64_t prime;
    std::vector<std::size_t> betti;
    std::vector<std::size_t> boundary_ranks;
    // cycles[d][j] represents homology generator j in the input basis.
    std::vector<ChainColumns> cycles;
    // Empty unless a chain map was supplied. Columns in the above basis.
    std::vector<ChainColumns> induced_columns;
};

namespace homology_detail {
using Scalar = std::int64_t;
using Index = std::size_t;
using Matrix = ChainColumns;
using Column = SparseChain;
using Matrices = std::vector<Matrix>;

// Products of two residues and one addition fit in signed 64 bits.
inline void check_prime(Scalar p) {
    if (p < 2 || p > 2147483647 || (p > 2 && p % 2 == 0))
        throw std::invalid_argument("Expected a prime between 2 and 2147483647.");
    for (Scalar q = 3; q * q <= p; q += 2)
        if (p % q == 0) throw std::invalid_argument("The modulus must be prime.");
}

inline Scalar inverse(Scalar value, Scalar p) {
    // All callers supply nonzero pivots and p is prime.
    Scalar result = 1;
    for (Scalar exponent = p - 2; exponent; exponent /= 2) {
        if (exponent % 2) result = result * value % p;
        value = value * value % p;
    }
    return result;
}

inline void scale(Column& column, Scalar factor, Scalar p) {
    if (factor != 1)
        for (auto& entry : column) entry.second = entry.second * factor % p;
}

// All columns stay sorted by increasing row with no stored zeros.
inline void add_scaled(Column& a, const Column& b, Scalar factor, Scalar p) {
    if (!factor || b.empty()) return;
    if (a.empty()) {
        a = b;
        scale(a, factor, p);
        return;
    }
    // Long diagonal maps and unit pivot columns need no full merge.
    if (a.back().first < b.front().first) {
        for (const auto& term : b) a.emplace_back(term.first, factor * term.second % p);
        return;
    }
    if (b.size() == 1 && a.back().first == b.front().first) {
        auto& value = a.back().second;
        value = (value + factor * b.front().second) % p;
        if (!value) a.pop_back();
        return;
    }
    Column result;
    result.reserve(a.size() + b.size());
    auto i = a.cbegin();
    auto j = b.cbegin();
    while (i != a.end() || j != b.end()) {
        if (j == b.end() || (i != a.end() && i->first < j->first)) {
            result.push_back(*i++);
        } else {
            const Index row = j->first;
            Scalar value = factor * j->second;
            ++j;
            if (i != a.end() && i->first == row) {
                value += i->second;
                ++i;
            }
            value %= p;
            if (value) result.emplace_back(row, value);
        }
    }
    a.swap(result);
}

inline Matrices unpack(const std::vector<Index>& counts, const ChainEntries& entries,
                       Scalar p, bool boundary) {
    if (entries.size() != counts.size())
        throw std::invalid_argument("Supply one matrix per degree.");
    Matrices matrices(counts.size());
    for (Index d = 0; d < counts.size(); ++d) {
        const Index rows = boundary ? (d == 0 ? 0 : counts[d - 1]) : counts[d];
        auto& matrix = matrices[d];
        matrix.resize(counts[d]);
        for (const auto& term : entries[d]) {
            Index row, col;
            Scalar value;
            std::tie(row, col, value) = term;
            if (row >= rows || col >= counts[d])
                throw std::out_of_range("Chain matrix index outside the given dimensions.");
            value %= p;
            if (value < 0) value += p;
            if (value) matrix[col].emplace_back(row, value);
        }
        for (auto& column : matrix) {
            std::sort(column.begin(), column.end());
            Index n = 0;
            for (const auto& term : column) {
                if (n && column[n - 1].first == term.first) {
                    auto& value = column[n - 1].second;
                    value = (value + term.second) % p;
                    if (!value) --n;
                } else {
                    column[n++] = term;
                }
            }
            column.resize(n);
        }
    }
    return matrices;
}

inline Column apply_matrix(const Matrix& matrix, const Column& column, Scalar p) {
    Column image;
    // A long sum of interleaved columns can otherwise repeatedly copy
    // the whole partial image. Keep the small cubical products contiguous.
    if (column.size() > 16) {
        std::map<Index, Scalar> sums;
        for (const auto& term : column) {
            for (const auto& entry : matrix[term.first]) {
                auto& value = sums[entry.first];
                value = (value + term.second * entry.second) % p;
            }
        }
        for (const auto& term : sums)
            if (term.second) image.emplace_back(term);
        return image;
    }
    for (const auto& term : column)
        add_scaled(image, matrix[term.first], term.second, p);
    return image;
}

inline void validate(const Matrices& boundary, const Matrices& maps, Scalar p) {
    for (Index d = 1; d < boundary.size(); ++d) {
        for (Index j = 0; j < boundary[d].size(); ++j) {
            const auto& col = boundary[d][j];
            if (d > 1 && !apply_matrix(boundary[d - 1], col, p).empty())
                throw std::invalid_argument("Boundary squared is nonzero over the selected field.");
            if (!maps.empty() && apply_matrix(maps[d - 1], col, p)
                                != apply_matrix(boundary[d], maps[d][j], p))
                throw std::invalid_argument("The chain map does not commute with the boundary.");
        }
    }
}

// Incoming boundaries and the homology representatives are monic cycles
// with distinct pivots. Together they form a triangular basis of the kernel.
inline Matrix induced(const Matrix& map, const Matrix& incoming,
                      const Matrix& cycles, Scalar p) {
    std::vector<Index> generator(map.size(), cycles.size());
    for (Index k = 0; k < cycles.size(); ++k)
        generator[cycles[k].back().first] = k;
    Matrix result(cycles.size());
    for (Index j = 0; j < cycles.size(); ++j) {
        auto image = apply_matrix(map, cycles[j], p);
        while (!image.empty()) {
            const Index row = image.back().first;
            const Scalar value = image.back().second;
            if (!incoming[row].empty()) {
                add_scaled(image, incoming[row], p - value, p);
            } else {
                const Index k = generator[row];
                if (k == cycles.size()) throw std::logic_error("Missing cycle pivot.");
                result[j].emplace_back(k, value);
                add_scaled(image, cycles[k], p - value, p);
            }
        }
        std::reverse(result[j].begin(), result[j].end());
    }
    return result;
}

inline Homology compute(const std::vector<Index>& counts, const ChainEntries& entries,
                        Scalar p, const ChainEntries* chain_map, bool representatives) {
    check_prime(p);
    auto boundary = unpack(counts, entries, p, true);
    const auto maps = chain_map ? unpack(counts, *chain_map, p, false) : Matrices{};
    validate(boundary, maps, p);
    Homology result{};
    result.prime = p;
    result.betti.resize(counts.size());
    result.boundary_ranks.resize(counts.size());
    if (representatives) result.cycles.resize(counts.size());
    if (chain_map) result.induced_columns.resize(counts.size());
    Matrix incoming(counts.empty() ? 0 : counts.back());
    for (Index d = counts.size(); d > 0;) {
        --d;
        Matrix pivots(d ? counts[d - 1] : 0);
        Matrix lifts(representatives ? pivots.size() : 0);
        for (Index j = 0; j < counts[d]; ++j) {
            // The incoming cycle with leading term j expresses this
            // boundary column in terms of earlier columns. Skip it.
            if (!incoming[j].empty()) continue;
            auto& col = boundary[d][j];
            Column lift;
            if (representatives) lift.emplace_back(j, 1);
            while (!col.empty()) {
                const Index row = col.back().first;
                if (pivots[row].empty()) break;
                const Scalar factor = p - col.back().second;
                add_scaled(col, pivots[row], factor, p);
                if (representatives) add_scaled(lift, lifts[row], factor, p);
            }
            if (col.empty()) {
                ++result.betti[d];
                if (representatives) result.cycles[d].push_back(std::move(lift));
            } else {
                const Index row = col.back().first;
                const Scalar factor = inverse(col.back().second, p);
                scale(col, factor, p);
                pivots[row] = std::move(col);
                if (representatives) {
                    scale(lift, factor, p);
                    lifts[row] = std::move(lift);
                }
                ++result.boundary_ranks[d];
            }
        }
        if (chain_map)
            result.induced_columns[d] = induced(maps[d], incoming, result.cycles[d], p);
        incoming = std::move(pivots);
    }
    return result;
}
} // namespace homology_detail

// Validate and compute over the selected prime field. Separate overloads
// distinguish an omitted map from a supplied zero endomorphism.
inline Homology homology(const std::vector<std::size_t>& counts,
                         const ChainEntries& boundary, std::int64_t prime) {
    return homology_detail::compute(counts, boundary, prime, nullptr, true);
}

inline Homology homology(const std::vector<std::size_t>& counts, const ChainEntries& boundary,
                         std::int64_t prime, const ChainEntries& chain_map) {
    return homology_detail::compute(counts, boundary, prime, &chain_map, true);
}

inline std::vector<std::size_t> betti_numbers(const std::vector<std::size_t>& counts,
                                             const ChainEntries& boundary, std::int64_t prime) {
    return homology_detail::compute(counts, boundary, prime, nullptr, false).betti;
}

} // namespace chomp_b
