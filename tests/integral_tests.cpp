// CHomP-B. MIT license. See LICENSE.
#include <chomp_b/Cubical.h>
#include <chomp_b/IntegralFiltration.h>
#include <chomp_b/RookComplex.h>

#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {
using namespace chomp_b;
using Sizes = std::vector<std::size_t>;
constexpr auto low = (std::numeric_limits<std::int64_t>::min)();
constexpr auto high = (std::numeric_limits<std::int64_t>::max)();

void check(bool ok) {
    if (!ok) throw std::runtime_error("Unexpected integral homology result.");
}

template<class Error, class Action>
void rejects(Action action) {
    try {
        action();
    } catch (const Error&) {
        return;
    }
    throw std::runtime_error("Invalid integer input accepted.");
}

void smith() {
    check(smith_factors(0, 0, {}).empty());
    check(smith_factors(1, 1, {{0, 0, low}, {0, 0, high}, {0, 0, 1}}).empty());
    check(smith_factors(2, 3, {{0, 0, -6}, {0, 1, 4}, {1, 1, -12}}) == SmithFactors{2, 36});
    check(smith_factors(3, 3, {{0, 0, 12}, {1, 1, 20}, {2, 2, 18}}) == SmithFactors{2, 12, 180});
    const IntegerCoefficient a = IntegerCoefficient(1) << 63;
    check(smith_factors(3, 3, {{0, 0, low}, {0, 1, 1}, {1, 1, low},
                               {1, 2, 1}, {2, 2, low}}) == SmithFactors{1, 1, a * a * a});
    ChainEntries::value_type diagonal;
    const std::size_t n = 4096;
    for (std::size_t i = 0; i < 2 * n; ++i) diagonal.emplace_back(i, i, i < n ? 2 : 3);
    const auto result = smith_factors(2 * n, 2 * n, diagonal);
    check(result.size() == 2 * n);
    for (std::size_t i = 0; i < result.size(); ++i) check(result[i] == (i < n ? 1 : 6));
}

void homology_groups() {
    const auto h = integral_homology({1, 1, 1}, {{}, {}, {{0, 0, 12}}});
    check(h.betti == Sizes{1, 0, 0} && h.torsion[1] == SmithFactors{12});
    check(h.betti_mod(2) == Sizes{1, 1, 1} && h.betti_mod(3) == Sizes{1, 1, 1});
    check(h.betti_mod(5) == h.betti);
    const auto pair = cubical_cell_pair(1, {{{0}, 1}}, {{{0}, 0}, {{1}, 0}});
    check(integral_homology(pair.counts, pair.boundary).betti == Sizes{0, 1});
    rejects<std::invalid_argument>([&] { h.betti_mod(12); });
    rejects<std::invalid_argument>([] {
        integral_homology({1, 1, 1}, {{}, {{0, 0, low}}, {{0, 0, low}}});
    });
    rejects<std::out_of_range>([] { smith_factors(1, 1, {{1, 0, 0}}); });
}

void intervals() {
    const CellGrades grades{{low, 0}, {0, high}};
    const ChainEntries entries{{}, {{0, 0, high}, {1, 0, 1}, {1, 1, high}}};
    const IntegralFiltration model(grades, entries);
    const IntegerCoefficient factor = IntegerCoefficient(high) * high;
    check(model.levels().size() == 3 && model.active_grades().size() == 2);
    check(model.interval(low, high).smith_factors[1] == SmithFactors{1, factor});
    check(model.interval(0, 0).smith_factors[1] == SmithFactors{1});
    check(model.interval(low, 0).betti == Sizes{1, 0});
    check(model.interval(1, 1).betti == Sizes{0, 0});
    check(integral_by_grade(grades, entries).at(0).betti == Sizes{0, 0});
    rejects<std::invalid_argument>([&] { model.interval(4, 3); });
    rejects<std::invalid_argument>([] {
        IntegralFiltration invalid({{2}, {0}}, {{}, {{0, 0, 1}}});
    });
    const auto grid = rook_complex({6}, {1, 0, 5, 2, 3, 4});
    const IntegralFiltration bistable(grid.grades, grid.boundary);
    check(bistable.interval(0, 5).betti == Sizes{1, 0});
    check(bistable.interval(5, 5).betti == Sizes{0, 1});
}
} // namespace

int main() {
    smith();
    homology_groups();
    intervals();
}
