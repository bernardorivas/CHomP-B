// CHomP-B. MIT license. See LICENSE.
#include <chomp_b/RookComplex.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {

using Index = std::size_t;
using Grade = std::int64_t;
using Entry = std::tuple<Index, Index, Grade>;
using chomp_b::rook_complex;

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

void test_scalar() {
  const auto c = rook_complex({4}, {7, 4, 9, -2}, 8);
  check(c.grades == std::vector<std::vector<Grade>>{{-2, 4, 4, -2}, {7, 4, 9}},
        "Incorrect scalar grading at the padded endpoints.");
  check(c.boundary[0].empty(), "Unexpected zero-dimensional boundary.");
  check(c.boundary[1] == std::vector<Entry>{{0, 0, 1}, {1, 0, -1},
                                          {1, 1, 1}, {2, 1, -1},
                                          {2, 2, 1}, {3, 2, -1}},
        "Incorrect scalar orientation.");
}

void test_rectangle() {
  // The low grade at flat position 3 contributes to vertex (0,1)
  // through PyCHomP's twisted left coface, even after its cell is removed.
  std::vector<Grade> top(24, 10);
  top[3] = -5;
  const auto c = rook_complex({4, 6}, top, 96);
  check(c.grades[0].size() == 24 && c.grades[1].size() == 38 &&
        c.grades[2].size() == 15, "Wrong ordinary rectangle size.");
  check(c.grades[0][4] == -5 && c.grades[0][0] == 10, "Wrong twisted minimum.");
  check(c.grades[1][18 + 4] == -5, "Wrong left coface of vertical edge.");
  check(*std::min_element(c.grades[2].begin(), c.grades[2].end()) == 10,
        "Right-fringe top cell retained.");
  // The 18 horizontal edges precede the 20 vertical ones.
  const std::vector<Entry> first{{18, 0, 1}, {19, 0, -1}, {0, 0, -1}, {3, 0, 1}};
  check(std::equal(first.begin(), first.end(), c.boundary[2].begin()),
        "Incorrect rectangle orientation.");
}

void test_grid(const std::vector<Index>& boxes) {
  const Index dim = boxes.size();
  const Index block = std::accumulate(boxes.begin(), boxes.end(), Index(1),
                                      [](Index a, Index b) { return a * b; });
  std::vector<Grade> top(block);
  for (Index i = 0; i < block; ++i) top[i] = Grade((17 * i + 3) % 29) - 12;
  const auto c = rook_complex(boxes, top);
  // Independent oracle. For each position and extent mask, enumerate all
  // incident top boxes by subsets of collapsed axes. Keep only ordinary cells.
  std::vector<std::vector<Grade>> expected(dim + 1);
  for (Index s = 0; s < (Index(1) << dim); ++s) {
    for (Index p = 0; p < block; ++p) {
      Index degree = 0, stride = 1;
      std::vector<Index> star{p};
      bool fringe = false;
      for (Index d = 0; d < dim; ++d) {
        if (s & (Index(1) << d)) {
          ++degree;
          if (p / stride % boxes[d] == boxes[d] - 1) fringe = true;
        } else {
          const Index old = star.size();
          for (Index i = 0; i < old; ++i) star.push_back((star[i] + block - stride) % block);
        }
        stride *= boxes[d];
      }
      if (fringe) continue;
      Grade minimum = top[p];
      for (Index q : star) minimum = std::min(minimum, top[q]);
      expected[degree].push_back(minimum);
    }
  }
  check(c.grades == expected, "Incorrect incident minimum or shape ordering.");
  check(c.boundary.size() == dim + 1 && c.boundary[0].empty(), "Wrong boundary degrees.");
  for (Index d = 1; d <= dim; ++d) {
    check(c.boundary[d].size() == 2 * d * c.grades[d].size(), "Wrong incidence count.");
    for (const auto& entry : c.boundary[d]) {
      const Index row = std::get<0>(entry), col = std::get<1>(entry);
      check(c.grades[d - 1].at(row) <= c.grades[d].at(col), "Boundary raises grade.");
    }
    if (d == 1) continue;
    std::vector<std::vector<Entry>> lower(c.grades[d - 1].size());
    for (const auto& entry : c.boundary[d - 1]) lower.at(std::get<1>(entry)).push_back(entry);
    std::vector<Grade> square(c.grades[d - 2].size() * c.grades[d].size());
    for (const auto& entry : c.boundary[d]) {
      for (const auto& face : lower.at(std::get<0>(entry))) {
        const Index index = std::get<1>(entry) * c.grades[d - 2].size() + std::get<0>(face);
        square.at(index) += std::get<2>(entry) * std::get<2>(face);
      }
    }
    check(std::all_of(square.begin(), square.end(), [](Grade v) { return v == 0; }),
          "Integral boundary square is nonzero.");
  }
}

void test_invalid() {
  expect_error<std::invalid_argument>([] { rook_complex({}, {}); });
  for (Index width : {0, 1, 2, 3, 5})
    expect_error<std::invalid_argument>([&] { rook_complex({width}, {}); });
  expect_error<std::invalid_argument>([] { rook_complex({4}, {1, 2, 3}); });
  expect_error<std::invalid_argument>([] { rook_complex({4}, {1, 2, 3, 4, 5}); });
  expect_error<std::length_error>([] { rook_complex({4}, {1, 2, 3, 4}, 7); });
  expect_error<std::length_error>([] { rook_complex({4, 6}, std::vector<Grade>(24), 95); });
  expect_error<std::overflow_error>([] { rook_complex({(std::numeric_limits<Index>::max)() - 1}, {}); });
  expect_error<std::overflow_error>([] { rook_complex(std::vector<Index>(64, 4), {}); });
}

} // namespace

int main() {
  test_scalar();
  test_rectangle();
  test_grid({4, 6});
  test_grid({6, 4, 8});
  test_grid({4, 4, 4, 4});
  test_invalid();
}
