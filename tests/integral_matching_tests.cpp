// CHomP-B. MIT license. See LICENSE.
#include <chomp_b/IntegralFiltration.h>
#include <chomp_b/RookComplex.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <random>
#include <set>
#include <stdexcept>
#include <vector>

namespace {
using namespace chomp_b;
using Grade = std::int64_t;
using Index = std::size_t;
using Sizes = std::vector<Index>;

void check(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

void compare(const IntegralHomology& a, const IntegralHomology& b) {
    check(a.betti == b.betti, "Different free ranks.");
    check(a.torsion == b.torsion, "Different torsion.");
    check(a.boundary_ranks == b.boundary_ranks, "Different original boundary ranks.");
    check(a.smith_factors == b.smith_factors, "Different original Smith factors.");
}

// Form the interval quotient of the original ordinary cubical complex
// without performing any filtered cancellations.
IntegralHomology original_interval(const RookComplex& c, Grade lower, Grade upper) {
    Sizes counts(c.grades.size());
    std::vector<Sizes> positions(c.grades.size());
    ChainEntries boundary(c.grades.size());
    for (Index d = 0; d < c.grades.size(); ++d) {
        const auto& grades = c.grades[d];
        positions[d].resize(grades.size(), grades.size());
        for (Index j = 0; j < grades.size(); ++j)
            if (lower <= grades[j] && grades[j] <= upper)
                positions[d][j] = counts[d]++;
        for (const auto& term : c.boundary[d]) {
            const auto row = positions[d - 1][std::get<0>(term)];
            const auto col = positions[d][std::get<1>(term)];
            if (row < counts[d - 1] && col < counts[d])
                boundary[d].emplace_back(row, col, std::get<2>(term));
        }
    }
    return integral_homology(counts, boundary);
}

void verify(const Sizes& boxes, const std::vector<Grade>& top) {
    const RookMatching matching(boxes, top);
    const IntegralFiltration model(matching);
    const auto local = integral_by_grade(matching);
    const auto original = rook_complex(boxes, top);
    std::set<Grade> levels;
    for (const auto& row : original.grades) levels.insert(row.begin(), row.end());
    check(model.levels() == std::vector<Grade>(levels.begin(), levels.end()),
          "Lost a grade in matching.");
    check(local.size() == levels.size(), "Wrong number of local groups.");
    std::set<Grade> active;
    for (const auto& row : model.grades()) {
        check(std::is_sorted(row.begin(), row.end()), "Unsorted residual grades.");
        active.insert(row.begin(), row.end());
    }
    check(model.active_grades() == std::vector<Grade>(active.begin(), active.end()),
          "Incorrect surviving grades.");

    // Also check empty intervals and endpoints outside the original grades.
    levels.insert((std::numeric_limits<Grade>::min)());
    levels.insert((std::numeric_limits<Grade>::max)());
    levels.insert(1);
    for (auto lo = levels.begin(); lo != levels.end(); ++lo) {
        for (auto hi = lo; hi != levels.end(); ++hi) {
            const auto expected = original_interval(original, *lo, *hi);
            compare(model.interval(*lo, *hi), expected);
            if (lo == hi && local.count(*lo)) compare(local.at(*lo), expected);
        }
    }
}

void examples() {
    const auto low = (std::numeric_limits<Grade>::min)();
    const auto high = (std::numeric_limits<Grade>::max)();
    verify({4}, {high, 0, low, 2});
    verify({6}, {1, 0, 5, 2, 3, 4});
    verify({4, 6}, std::vector<Grade>(24, -7));
    // A unique low fringe grade propagates to the ordinary rectangle.
    std::vector<Grade> seam(24, high);
    seam[3] = low;
    verify({4, 6}, seam);

    // Only the central top cube has grade zero. Its interior is a
    // relative 2-cell, and the low-grade annulus has a 1-cycle.
    std::vector<Grade> hole(16, 2);
    for (Index y = 0; y < 3; ++y)
        for (Index x = 0; x < 3; ++x)
            hole[x + 4 * y] = (x == 1 && y == 1) ? 0 : -1;
    verify({4, 4}, hole);
    const IntegralFiltration annulus(RookMatching({4, 4}, hole));
    check(annulus.interval(-1, -1).betti == Sizes{1, 1, 0}, "Lost annulus generator.");
    check(annulus.interval(0, 0).betti == Sizes{0, 0, 1}, "Lost relative square.");
}

void randomized() {
    std::mt19937 engine(317);
    std::uniform_int_distribution<int> grade(-2, 2);
    for (const Sizes& boxes : {Sizes{4}, Sizes{4, 4}, Sizes{6, 4}, Sizes{4, 4, 4}}) {
        Index count = 1;
        for (Index n : boxes) count *= n;
        for (int trial = 0; trial < 12; ++trial) {
            std::vector<Grade> top(count);
            for (auto& g : top) g = grade(engine);
            verify(boxes, top);
        }
    }
}

} // namespace

int main() {
    examples();
    randomized();
}
