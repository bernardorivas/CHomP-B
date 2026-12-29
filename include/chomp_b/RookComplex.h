// CHomP-B. MIT license. See LICENSE.
#pragma once

#include "RookGrid.h"

#include <tuple>

namespace chomp_b {

struct RookComplex {
  // Local cell numbers in each degree preserve PyCHomP's order after
  // dropping fringe cells. Entries are (face, cell, signed incidence).
  std::vector<std::vector<std::int64_t>> grades;
  std::vector<std::vector<std::tuple<std::size_t, std::size_t, std::int64_t>>> boundary;
};

// The limit counts all cells of the padded grid, including fringe cells.
// First grade that entire grid using PyCHomP's flattened periodic offsets.
// Then keep the ordinary rectangular subcomplex with its inherited grades.
inline RookComplex rook_complex(const std::vector<std::size_t>& boxes,
                                const std::vector<std::int64_t>& top_grades,
                                std::size_t max_cells = 1000000) {
  using Index = std::size_t;
  const rook_detail::Grid grid(boxes, top_grades, max_cells);
  RookComplex result;
  result.grades.resize(boxes.size() + 1);
  result.boundary.resize(boxes.size() + 1);
  std::vector<Index> local(grid.grades.size());
  for (Index s = 0; s < grid.degree.size(); ++s) {
    const Index k = grid.degree[s];
    for (Index p = 0; p < grid.block; ++p) {
      if (s & grid.fringe[p]) continue;
      const Index x = s * grid.block + p;
      const Index col = result.grades[k].size();
      local[x] = col;
      result.grades[k].push_back(grid.grades[x]);
      rook_detail::faces(x, grid.block, grid.stride, [&](Index y, int sign) {
        result.boundary[k].emplace_back(local[y], col, sign);
      });
    }
  }
  return result;
}

} // namespace chomp_b
