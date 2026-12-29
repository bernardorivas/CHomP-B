// CHomP-B. MIT license. See LICENSE.
#include <chomp_b/Grading.h>
#include <chomp_b/Order.h>

#include <algorithm>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {

using Index = std::size_t;
using Rows = std::vector<std::vector<Index>>;
using chomp_b::extend_minimum;
using chomp_b::restrict_order;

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

// Independent small-graph oracle. Close the full DAG first, then test
// each pair for an intermediate retained grade. Rank counts the longest
// descending chain, including chains that skip unselected grades.
void compare_order(const Rows& dag, const std::vector<bool>& retained) {
  const Index n = dag.size();
  std::vector<std::vector<bool>> reach(n, std::vector<bool>(n));
  for (Index v = 0; v < n; ++v)
    for (Index u : dag[v]) reach[v][u] = true;
  for (Index w = 0; w < n; ++w)
    for (Index v = 0; v < n; ++v)
      for (Index u = 0; u < n; ++u)
        if (reach[v][w] && reach[w][u]) reach[v][u] = true;

  const auto result = restrict_order(dag, retained);
  check(result.covers.size() == n && result.rank.size() == n, "Wrong grade count.");
  for (Index v = 0; v < n; ++v) {
    std::vector<Index> covers;
    Index longest = 0;
    if (retained[v]) {
      for (Index u = v; u > 0; ) {
        --u;
        if (!retained[u] || !reach[v][u]) continue;
        bool between = false;
        for (Index w = u + 1; w < v; ++w)
          if (retained[w] && reach[v][w] && reach[w][u]) between = true;
        if (!between) covers.push_back(u);
      }
      // Enumerate subsets of lower grades and follow each in descending order.
      for (Index subset = 1; subset < (Index(1) << v); ++subset) {
        Index last = v, length = 0;
        for (Index u = v; u > 0; ) {
          --u;
          if (!(subset & (Index(1) << u))) continue;
          if (!retained[u] || !reach[last][u]) break;
          ++length;
          last = u;
        }
        longest = std::max(longest, length);
      }
    }
    check(result.covers[v] == covers, "Incorrect covers or cover order.");
    check(result.rank[v] == longest, "Incorrect rank.");
  }
}

void test_order() {
  // All reverse-topologically numbered DAGs through five vertices, with
  // every selection of retained vertices, including the empty selection.
  for (Index n = 0; n <= 5; ++n) {
    const Index bits = n ? n * (n - 1) / 2 : 0;
    for (Index edges = 0; edges < (Index(1) << bits); ++edges) {
      Rows dag(n);
      Index bit = 0;
      for (Index v = 0; v < n; ++v)
        for (Index u = 0; u < v; ++u)
          if (edges & (Index(1) << bit++)) dag[v].push_back(u);
      for (Index selection = 0; selection < (Index(1) << n); ++selection) {
        std::vector<bool> retained(n);
        for (Index v = 0; v < n; ++v) retained[v] = selection & (Index(1) << v);
        compare_order(dag, retained);
      }
    }
  }
  // Unsorted duplicates, two branches through omitted grades, and a shortcut.
  compare_order({{}, {0}, {0}, {0, 2, 1, 1}, {1, 2}, {4, 0, 3, 3}},
                {true, false, false, true, true, true});
  expect_error<std::invalid_argument>([] { restrict_order({{}}, {}); });
  expect_error<std::invalid_argument>([] { restrict_order({{0}}, {true}); });
  expect_error<std::invalid_argument>([] { restrict_order({{1}, {}}, {false, false}); });
  expect_error<std::invalid_argument>([] { restrict_order({{}, {2}}, {true, false}); });

  // The long sparse path should require neither recursive traversal nor
  // a quadratic reachability table. Keep every third vertex.
  const Index n = 100000;
  Rows chain(n);
  std::vector<bool> keep(n);
  for (Index v = 0; v < n; ++v) {
    if (v) chain[v].push_back(v - 1);
    keep[v] = v % 3 == 0;
  }
  const auto result = restrict_order(chain, keep);
  for (Index v = 0; v < n; ++v) {
    check(result.rank[v] == (keep[v] ? v / 3 : 0), "Incorrect sparse rank.");
    const auto& covers = result.covers[v];
    if (keep[v] && v) check(covers.size() == 1 && covers.front() == v - 3, "Lost path.");
    else check(covers.empty(), "Unexpected sparse cover.");
  }
}

void test_grading() {
  // Two adjacent squares. Vertices 0..5, edges 6..12, top cells 13 and
  // 14. The shared edge has a duplicate visit to its higher grade.
  const Rows rows = {{6, 10}, {6, 7, 11}, {7, 12}, {8, 10}, {8, 9, 11}, {9, 12},
                     {13}, {14}, {13}, {14}, {13}, {13, 14, 13}, {14}};
  std::vector<Index> visited;
  const auto grades = extend_minimum(15, std::vector<int>{12, -4}, [&](Index x, auto visit) {
    visited.push_back(x);
    for (Index y : rows.at(x)) visit(y);
  });
  check(grades == std::vector<int>({12, -4, -4, 12, -4, -4, 12, -4, 12, -4,
                                   12, -4, -4, 12, -4}), "Incorrect minimum grading.");
  check(visited == std::vector<Index>({12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0}),
        "Expected one visit per lower cell in reverse order.");

  auto none = [](Index, auto) {};
  check(extend_minimum(0, std::vector<int>{}, none).empty(), "Expected empty grading.");
  const std::vector<int> top = {9, 2, 7};
  check(extend_minimum(3, top, none) == top, "Top grades changed.");
  expect_error<std::invalid_argument>([&] { extend_minimum(2, top, none); });
  expect_error<std::invalid_argument>([&] { extend_minimum(1, std::vector<int>{}, none); });
  expect_error<std::invalid_argument>([&] { extend_minimum(4, top, none); });
  for (Index bad : {Index(0), Index(1), Index(5), std::numeric_limits<Index>::max()}) {
    expect_error<std::out_of_range>([&] {
      extend_minimum(5, top, [&](Index, auto visit) {
        visit(2);
        visit(bad);
      });
    });
  }
}

} // namespace

int main() {
  test_order();
  test_grading();
}
