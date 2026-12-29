// CHomP-B. MIT license. See LICENSE.
#include <chomp_b/Connection.h>
#include <chomp_b/Cubical.h>
#include <chomp_b/RookComplex.h>

#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {
using namespace chomp_b;
using Counts = std::vector<std::size_t>;

void check(bool ok) {
    if (!ok) throw std::runtime_error("Unexpected homology result.");
}

template<class Error, class Function>
void rejects(Function fn) {
    try {
        fn();
    } catch (const Error&) {
        return;
    }
    throw std::runtime_error("Invalid chain input accepted.");
}

void torsion() {
    const Counts counts{1, 1, 1};
    const ChainEntries boundary{{}, {}, {{0, 0, 2}}};
    const ChainEntries map{{{0, 0, 1}}, {{0, 0, -1}}, {{0, 0, -1}}};
    for (const auto p : {2, 3, 5, 2147483647}) {
        const auto h = homology(counts, boundary, p, map);
        check(h.betti == (p == 2 ? counts : Counts{1, 0, 0}));
        check(h.betti == betti_numbers(counts, boundary, p));
        check(h.induced_columns[0][0] == SparseChain{{0, 1}});
        check(h.induced_columns[1].size() == h.betti[1]);
        const auto cm = connection_matrix({{0}, {0}, {1}}, boundary, p);
        check(cm.counts == counts);
        check(cm.boundary[2].size() == (p == 2 ? 0u : 1u));
        check(betti_numbers(cm.counts, cm.boundary, p) == h.betti);
    }
}

void signed_incidence() {
    const auto square = cubical_pair(2, {{0, 0}});
    const auto cm = connection_matrix({{0, 0, 0, 0}, {0, 0, 0, 0}, {1}}, square.boundary, 5);
    check(cm.counts == Counts{1, 1, 1});
    check(cm.betti_by_grade.at(0) == Counts{1, 1, 0});
    check(cm.betti_by_grade.at(1) == Counts{0, 0, 1});
    check(cm.boundary[2].size() == 1);
    check(betti_numbers(cm.counts, cm.boundary, 5) == Counts{1, 0, 0});
    // One repeller with two attracting neighbors.
    const auto grid = rook_complex({6}, {1, 0, 5, 2, 3, 4});
    const auto rook = connection_matrix(grid.grades, grid.boundary, 5);
    check(rook.counts == Counts{2, 1} && rook.boundary[1].size() == 2);
    check(std::get<2>(rook.boundary[1][0]) + std::get<2>(rook.boundary[1][1]) == 5);
}

void limits_and_invariants() {
    constexpr auto low = (std::numeric_limits<std::int64_t>::min)();
    constexpr auto high = (std::numeric_limits<std::int64_t>::max)();
    const ChainEntries terms{{}, {{0, 0, low}, {0, 0, high}, {0, 0, 1}}};
    check(betti_numbers({1, 1}, terms, 2147483647) == Counts{1, 1});
    rejects<std::invalid_argument>([] { homology({}, {}, 561); });
    rejects<std::invalid_argument>([] { homology({1}, {}, 5); });
    rejects<std::out_of_range>([] { homology({1}, {{{0, 0, 0}}}, 2); });
    rejects<std::invalid_argument>([] {
        homology({1, 1, 1}, {{}, {{0, 0, 2}}, {{0, 0, 3}}}, 5);
    });
    rejects<std::invalid_argument>([] {
        homology({1, 1}, {{}, {{0, 0, 1}}}, 3, {{{0, 0, -1}}, {{0, 0, 1}}});
    });
    rejects<std::invalid_argument>([] {
        connection_matrix({{1}, {0}}, {{}, {{0, 0, 1}}}, 3);
    });
}

void long_columns() {
    const std::size_t n = 16384;
    ChainEntries boundary(2), identity(2), pairs(2);
    CellGrades grades{std::vector<std::int64_t>(n), std::vector<std::int64_t>(n + 1)};
    grades[1].back() = 1;
    for (std::size_t i = 0; i < n; ++i) {
        boundary[1].emplace_back(i, 0, 1);
        identity[0].emplace_back(i, i, 1);
        pairs[1].emplace_back(i, i, 1);
        pairs[1].emplace_back(i, n, 1);
    }
    identity[1].emplace_back(0, 0, 1);
    const auto result = homology({n, 1}, boundary, 5, identity);
    check(result.betti == Counts{n - 1, 0});
    check(result.induced_columns[0].back() == SparseChain{{n - 2, 1}});
    const auto cm = connection_matrix(grades, pairs, 5);
    check(cm.counts == Counts{0, 1} && cm.boundary[1].empty());
}
} // namespace

int main() {
    torsion();
    signed_incidence();
    limits_and_invariants();
    long_columns();
}
