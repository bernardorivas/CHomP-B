#include <chomp_b/Cubical.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {

using chomp_b::CubicalCell;
using chomp_b::CubicalPair;
using chomp_b::cubical_pair;
using chomp_b::cubical_cell_pair;
using Index = std::size_t;
using Coordinate = std::int64_t;
using Point = std::vector<Coordinate>;
using Cells = std::vector<CubicalCell>;

void check(bool condition, const char* message) {
  if (!condition) throw std::runtime_error(message);
}

template<class Error, class Action>
void expect_error(Action action) {
  try {
    action();
  } catch (const Error&) {
    return;
  }
  throw std::runtime_error("Expected exception was not raised.");
}

// Independent oracle for small coordinates. Encode each cell by twice its
// center, so a segment is odd and a point is even. Enumerate a Cartesian
// product for each generator rather than walking incidence lists.
Point center(const CubicalCell& cell) {
  Point point = cell.lower;
  for (Index j = 0; j < point.size(); ++j)
    point[j] = 2 * point[j] + static_cast<Coordinate>((cell.extent >> j) & 1);
  return point;
}

std::set<Point> closure(const Cells& generators) {
  std::set<Point> result;
  for (const auto& generator : generators) {
    std::vector<Point> points{center(generator)};
    for (Index j = 0; j < generator.lower.size(); ++j) {
      if (points[0][j] % 2 == 0) continue;
      const auto size = points.size();
      for (Index i = 0; i < size; ++i) {
        Point lower = points[i], upper = points[i];
        --lower[j];
        ++upper[j];
        points.push_back(lower);
        points.push_back(upper);
      }
    }
    result.insert(points.begin(), points.end());
  }
  return result;
}

void compare(const CubicalPair& result, Index dimension, const Cells& generators,
             const Cells& relative) {
  const auto all = closure(generators);
  const auto removed = closure(relative);
  check(result.counts.size() == dimension + 1 && result.cells.size() == dimension + 1 &&
        result.boundary.size() == dimension + 1, "Wrong number of degrees.");
  std::set<Point> expected;
  std::set_difference(all.begin(), all.end(), removed.begin(), removed.end(),
                      std::inserter(expected, expected.end()));
  std::set<Point> observed;
  using Incident = std::pair<Point, Point>;
  std::map<Incident, Coordinate> actual, oracle;
  for (Index d = 0; d <= dimension; ++d) {
    const auto& cells = result.cells[d];
    check(result.counts[d] == cells.size(), "Wrong cell count.");
    check(std::is_sorted(cells.begin(), cells.end()), "Unsorted cells.");
    for (const auto& cell : cells) {
      auto p = center(cell);
      check(observed.insert(p).second, "Duplicate generator.");
      const auto degree = std::count_if(p.begin(), p.end(),
                                        [](Coordinate x) { return x % 2 != 0; });
      check(static_cast<Index>(degree) == d, "Wrong degree.");
      for (Index j = 0; j < dimension; ++j) {
        if (p[j] % 2 == 0) continue;
        Coordinate sign = 1;
        for (Index k = 0; k < j; ++k)
          if (p[k] % 2 != 0) sign = -sign;
        for (Coordinate delta : {-1, 1}) {
          auto q = p;
          q[j] += delta;
          if (expected.count(q)) oracle[{q, p}] = -delta * sign;
        }
      }
    }
    for (const auto& entry : result.boundary[d]) {
      const auto i = std::get<0>(entry), j = std::get<1>(entry);
      check(d > 0 && i < result.counts[d - 1] && j < cells.size(), "Bad local index.");
      auto key = std::make_pair(center(result.cells[d - 1][i]), center(cells[j]));
      check(actual.emplace(key, std::get<2>(entry)).second, "Repeated incidence.");
    }
  }
  check(observed == expected, "Wrong cell support.");
  check(actual == oracle, "Signed boundary mismatch.");
  for (Index d = 2; d <= dimension; ++d) {
    std::map<std::pair<Index, Index>, Coordinate> square;
    for (const auto& a : result.boundary[d - 1])
      for (const auto& b : result.boundary[d])
        if (std::get<1>(a) == std::get<0>(b))
          square[{std::get<0>(a), std::get<1>(b)}] += std::get<2>(a) * std::get<2>(b);
    for (const auto& item : square) check(item.second == 0, "Boundary squared is nonzero.");
  }
}

void test_grid_pairs() {
  // Exhaustively assign each cube to the exterior, X outside A, or A.
  for (Index dimension = 0; dimension <= 3; ++dimension) {
    const Index cubes = Index{1} << dimension;
    Index assignments = 1;
    for (Index i = 0; i < cubes; ++i) assignments *= 3;
    for (Index code = 0; code < assignments; ++code) {
      std::vector<Point> x, a;
      Cells all, relative;
      Index digits = code;
      for (Index i = 0; i < cubes; ++i, digits /= 3) {
        if (digits % 3 == 0) continue;
        Point lower(dimension);
        for (Index j = 0; j < dimension; ++j)
          lower[j] = static_cast<Coordinate>((i >> j) & 1) - 1;
        x.push_back(lower);
        all.push_back({lower, cubes - 1});
        if (digits % 3 == 2) {
          a.push_back(lower);
          relative.push_back(all.back());
        }
      }
      auto result = cubical_pair(dimension, x, a);
      compare(result, dimension, all, relative);
      auto arbitrary = cubical_cell_pair(dimension, all, relative);
      check(result.cells == arbitrary.cells && result.boundary == arbitrary.boundary,
            "Generators disagree.");
    }
  }
}

void test_arbitrary_cells() {
  const Cells square{{{0, 0}, 3}};
  const Cells boundary{{{0, 0}, 1}, {{0, 1}, 1}, {{0, 0}, 2}, {{1, 0}, 2}};
  auto relative = cubical_cell_pair(2, square, boundary);
  compare(relative, 2, square, boundary);
  check(relative.counts == std::vector<Index>({0, 0, 1}) && relative.boundary[2].empty(),
        "Wrong square relative to its boundary.");
  const Cells mixed{{{-3, 1, 0}, 5}, {{-2, 1, 0}, 2}, {{0, 0, 0}, 0},
                    {{-2, 2, 0}, 4}, {{-3, 1, 0}, 5}};
  const Cells removed{{{-3, 1, 1}, 1}, {{-2, 1, 0}, 0}};
  auto result = cubical_cell_pair(3, mixed, removed);
  compare(result, 3, mixed, removed);
  Cells reversed(mixed.rbegin(), mixed.rend());
  auto reordered = cubical_cell_pair(3, reversed, removed);
  check(reordered.cells == result.cells && reordered.boundary == result.boundary,
        "Generator order changed degree-local indices.");
  auto full = cubical_pair(2, {{0, 0}, {0, 0}}, {{0, 0}}, 9);
  check(full.counts == std::vector<Index>({0, 0, 0}), "Expected zero quotient.");
  auto ring = cubical_pair(2, {{0, 0}, {0, 1}, {0, 2}, {1, 0}, {1, 2},
                               {2, 0}, {2, 1}, {2, 2}}, {}, 48);
  check(ring.counts == std::vector<Index>({16, 24, 8}), "Incorrect ring.");
}

void test_bounds() {
  const Coordinate high = (std::numeric_limits<Coordinate>::max)();
  const Coordinate low = (std::numeric_limits<Coordinate>::min)();
  auto extreme = cubical_cell_pair(2, {{{low, high}, 1}, {{high - 1, low}, 2}});
  check(extreme.counts == std::vector<Index>({4, 2, 0}), "Valid endpoint rejected.");
  auto last_axis = cubical_cell_pair(64, {{Point(64), std::uint64_t{1} << 63}}, {}, 3);
  check(last_axis.counts[0] == 2 && last_axis.counts[1] == 1, "Lost final axis.");
  check(cubical_pair(0, {{}}, {}, 1).counts == std::vector<Index>({1}), "Wrong point.");
  check(cubical_pair(2, {}, {}, 0).counts == std::vector<Index>({0, 0, 0}), "Wrong empty pair.");
  expect_error<std::invalid_argument>([] { cubical_pair(65, {}); });
  expect_error<std::invalid_argument>([] { cubical_pair(2, {{1}}); });
  expect_error<std::invalid_argument>([] { cubical_cell_pair(2, {{{0, 0}, 4}}); });
  expect_error<std::invalid_argument>([] { cubical_cell_pair(0, {{{}, 1}}); });
  expect_error<std::invalid_argument>([] { cubical_pair(1, {{0}}, {{1}}); });
  expect_error<std::invalid_argument>([] { cubical_cell_pair(1, {{{0}, 0}}, {{{0}, 1}}); });
  expect_error<std::invalid_argument>([] { cubical_cell_pair(2, {}, {{{0, 0}, 0}}); });
  expect_error<std::overflow_error>([&] { cubical_pair(1, {{high}}); });
  expect_error<std::overflow_error>([&] { cubical_cell_pair(1, {}, {{{high}, 1}}); });
  expect_error<std::length_error>([] { cubical_pair(0, {{}}, {}, 0); });
  expect_error<std::length_error>([] { cubical_pair(2, {{0, 0}}, {{0, 0}}, 8); });
  expect_error<std::length_error>([] { cubical_pair(2, {{0, 0}, {1, 0}}, {}, 14); });
  expect_error<std::length_error>([] {
    cubical_pair(64, {Point(64)}, {}, (std::numeric_limits<Index>::max)());
  });
}

} // namespace

int main() {
  test_grid_pairs();
  test_arbitrary_cells();
  test_bounds();
}
