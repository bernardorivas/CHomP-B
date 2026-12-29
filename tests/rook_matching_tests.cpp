// CHomP-B. MIT license. See LICENSE.
#include <chomp_b/RookComplex.h>
#include <chomp_b/RookMatching.h>

#include <random>

using namespace chomp_b;

static void check(bool condition) {
    if (!condition) throw std::runtime_error("Incorrect cubical matching.");
}

int main() {
    // One critical edge projects along a path too deep for recursive DFS.
    const std::size_t n = 100000;
    std::vector<std::int64_t> line(n, 1);
    line.front() = line[n - 2] = 0;
    line.back() = 2;
    const RookMatching path({n}, line);
    check(path.grades() == CellGrades{{0, 0}, {1}});
    check(path.pair_grades()[1].size() == n - 2);
    ChainEntries projected(2);
    path.differential_mod_two([&](std::size_t degree, std::size_t row, std::size_t column, unsigned char value) {
        projected.at(degree).emplace_back(row, column, value);
    });
    std::sort(projected[1].begin(), projected[1].end());
    check(projected == ChainEntries{{}, {{0, 0, 1}, {1, 0, 1}}});
    for (std::int64_t prime : {2, 3, 5, 2147483647}) {
        const auto cm = path.connection_matrix(prime);
        check(cm.boundary == ChainEntries{{}, {{0, 0, 1}, {1, 0, prime - 1}}});
    }

    // Every regular cell is either critical or belongs to exactly one pair.
    std::mt19937 rng(1729);
    for (int trial = 0; trial < 25; ++trial) {
        std::vector<std::int64_t> top(6 * 4 * 6);
        for (auto& g : top) g = rng() % 11;
        auto full = rook_complex({6, 4, 6}, top);
        const RookMatching reduced({6, 4, 6}, top);
        for (std::size_t d = 0; d < full.grades.size(); ++d) {
            auto cells = reduced.grades()[d];
            for (std::size_t j = d; j <= d + 1 && j < full.grades.size(); ++j) {
                const auto& pairs = reduced.pair_grades()[j];
                cells.insert(cells.end(), pairs.begin(), pairs.end());
            }
            auto expected = full.grades[d];
            std::sort(expected.begin(), expected.end());
            std::sort(cells.begin(), cells.end());
            check(cells == expected);
        }
        for (std::int64_t p : {2, 3, 5, 2147483647}) {
            const auto direct = connection_matrix(full.grades, full.boundary, p);
            check(reduced.connection_matrix(p).betti_by_grade == direct.betti_by_grade);
        }
    }
}
