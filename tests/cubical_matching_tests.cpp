// CHomP-B. MIT license. See LICENSE.
#include <chomp_b/CubicalMatching.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {
using namespace chomp_b;
using Index = std::size_t;
using Grade = std::int64_t;
using Sizes = std::vector<Index>;

void check(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

template<class Action>
void rejects(Action action) {
    try {
        action();
    } catch (const std::invalid_argument&) {
        return;
    }
    throw std::runtime_error("Invalid cubical input accepted.");
}

void compare(const CubicalPair& pair, const CellGrades& grades, const CubicalMatching& match) {
    const auto& critical = match.grades();
    const auto& units = match.pair_grades();
    check(critical.size() == grades.size() && units.size() == grades.size(),
          "Wrong number of degrees.");
    // Every retained cell or matched endpoint is counted exactly once.
    for (Index d = 0; d < grades.size(); ++d) {
        auto reconstructed = critical[d];
        reconstructed.insert(reconstructed.end(), units[d].begin(), units[d].end());
        if (d + 1 < grades.size())
            reconstructed.insert(reconstructed.end(), units[d + 1].begin(), units[d + 1].end());
        auto expected = grades[d];
        std::sort(reconstructed.begin(), reconstructed.end());
        std::sort(expected.begin(), expected.end());
        check(reconstructed == expected, "Wrong matched grades.");
    }
    for (Grade p : {2, 3, 5}) {
        const auto original = connection_matrix(grades, pair.boundary, p);
        const auto reduced = match.connection_matrix(p);
        check(original.betti_by_grade == reduced.betti_by_grade, "Wrong grade homology.");
        check(betti_numbers(pair.counts, pair.boundary, p) ==
              betti_numbers(reduced.counts, reduced.boundary, p), "Wrong total homology.");

        // A filtered matching must also preserve the homology of every
        // interval quotient, including intervals spanning multiple grades.
        for (const auto& first : original.betti_by_grade)
            for (const auto& last : original.betti_by_grade) {
                if (last.first < first.first) continue;
                auto interval = [&](const CellGrades& g, const ChainEntries& boundary) {
                    ChainEntries entries(g.size());
                    Sizes counts(g.size());
                    std::vector<Sizes> positions(g.size());
                    for (Index d = 0; d < g.size(); ++d) {
                        positions[d].resize(g[d].size(), g[d].size());
                        for (Index j = 0; j < g[d].size(); ++j)
                            if (first.first <= g[d][j] && g[d][j] <= last.first)
                                positions[d][j] = counts[d]++;
                        for (const auto& term : boundary[d]) {
                            const auto i = positions[d - 1][std::get<0>(term)];
                            const auto j = positions[d][std::get<1>(term)];
                            if (i < counts[d - 1] && j < counts[d])
                                entries[d].emplace_back(i, j, std::get<2>(term));
                        }
                    }
                    return betti_numbers(counts, entries, p);
                };
                check(interval(grades, pair.boundary) == interval(reduced.grades, reduced.boundary),
                      "Wrong interval homology.");
            }
    }
}

void examples() {
    const auto square = cubical_pair(2, {{0, 0}});
    const CubicalMatching contractible(square);
    check(contractible.grades() == CellGrades{{0}, {}, {}}, "Square did not collapse.");
    const auto relative = cubical_cell_pair(2, {{{0, 0}, 3}},
        {{{0, 0}, 1}, {{0, 1}, 1}, {{0, 0}, 2}, {{1, 0}, 2}});
    check(CubicalMatching(relative).grades() == CellGrades{{}, {}, {0}}, "Lost relative square.");
    const auto ring = cubical_pair(2, {{0, 0}, {1, 0}, {2, 0}, {0, 1},
                                      {2, 1}, {0, 2}, {1, 2}, {2, 2}});
    CellGrades grades(3);
    for (Index d = 0; d < grades.size(); ++d) grades[d].resize(ring.counts[d]);
    compare(ring, grades, CubicalMatching(ring));

    // A long interval with two separated minima. The central critical
    // edge projects along the two arms with opposite coefficients.
    const auto interval = cubical_pair(1, {{-1}, {0}, {1}, {2}});
    const CellGrades separated{{0, 3, 3, 3, 0}, {3, 3, 3, 3}};
    const CubicalMatching two_minima(interval, separated);
    const auto matrix = two_minima.connection_matrix(5);
    check(matrix.counts == Sizes{2, 1}, "Lost scalar connection.");
    check(matrix.boundary[1] == ChainEntries::value_type{{0, 0, 1}, {1, 0, 4}},
          "Wrong signed scalar connection.");
    compare(interval, separated, two_minima);

    // An arbitrary mixed-dimensional quotient contains an isolated
    // vertex and a square attached to a vertical edge at one endpoint.
    const auto mixed = cubical_cell_pair(3, {{{-2, 0, 0}, 3}, {{-1, 1, 0}, 4}, {{4, 0, 0}, 0}},
                                         {{{-2, 0, 0}, 1}});
    CellGrades times(4);
    for (Index d = 0; d < times.size(); ++d)
        for (const auto& cell : mixed.cells[d]) times[d].push_back(cell.lower[1] + static_cast<Grade>(d));
    compare(mixed, times, CubicalMatching(mixed, times));

    const auto point = cubical_pair(0, {{}});
    check(CubicalMatching(point).grades() == CellGrades{{0}}, "Lost point.");
    const auto empty = cubical_pair(3, {});
    check(CubicalMatching(empty).connection_matrix(2).counts == Sizes{0, 0, 0, 0},
          "Unexpected cells.");
    const auto axis = cubical_cell_pair(64, {{std::vector<Grade>(64), std::uint64_t{1} << 63}});
    check(CubicalMatching(axis).grades()[0] == std::vector<Grade>{0}, "Lost final axis.");
}

void small_pairs() {
    // All 81 assignments of four squares to the exterior, X minus A, or A.
    for (Index code = 0; code < 81; ++code) {
        std::vector<std::vector<Grade>> cubes, relative;
        Index digits = code;
        for (Index i = 0; i < 4; ++i, digits /= 3) {
            if (digits % 3 == 0) continue;
            cubes.push_back({static_cast<Grade>(i % 2), static_cast<Grade>(i / 2)});
            if (digits % 3 == 2) relative.push_back(cubes.back());
        }
        auto pair = cubical_pair(2, cubes, relative);
        CellGrades grades(3);
        for (Index d = 0; d < grades.size(); ++d)
            for (const auto& cell : pair.cells[d])
                grades[d].push_back((cell.lower[0] + cell.lower[1] + static_cast<Grade>(d)) / 2);
        for (auto& entries : pair.boundary) std::reverse(entries.begin(), entries.end());
        compare(pair, grades, CubicalMatching(pair, grades));
    }
}

void invalid() {
    const auto pair = cubical_pair(2, {{0, 0}});
    rejects([] { CubicalMatching(CubicalPair{}); });
    rejects([&] { CubicalMatching(pair, {{0}, {}, {}}); });
    rejects([&] { CubicalMatching(pair, {{0, 0, 0, 1}, {0, 0, 0, 0}, {0}}); });
    auto wrong = pair;
    wrong.counts[1] = (std::numeric_limits<Index>::max)();
    rejects([&] { CubicalMatching m(wrong); });
    wrong = pair;
    wrong.cells[0][1] = wrong.cells[0][0];
    rejects([&] { CubicalMatching m(wrong); });
    wrong = pair;
    wrong.cells[1][0].extent = 3;
    rejects([&] { CubicalMatching m(wrong); });
    wrong = pair;
    wrong.boundary[1].emplace_back(0, 0, 1);
    rejects([&] { CubicalMatching m(wrong); });
    wrong = pair;
    std::get<2>(wrong.boundary[2].front()) *= -1;
    rejects([&] { CubicalMatching m(wrong); });
    wrong = pair;
    wrong.boundary[2].pop_back();
    rejects([&] { CubicalMatching m(wrong); });
    wrong = pair;
    wrong.boundary[2].emplace_back(0, 1, 1);
    rejects([&] { CubicalMatching m(wrong); });
    // The square has just one retained edge with two endpoints. Its
    // listed incidence agrees with that support but its square is nonzero.
    const CubicalPair invalid_pair{{2, 1, 1}, {{}, {{0, 0, 1}, {1, 0, -1}}, {{0, 0, -1}}},
                                  {{{{0, 0}, 0}, {{1, 0}, 0}}, {{{0, 0}, 1}}, {{{0, 0}, 3}}}};
    rejects([&] { CubicalMatching m(invalid_pair); });
}

} // namespace

int main() {
    examples();
    small_pairs();
    invalid();
}
