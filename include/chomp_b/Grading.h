// CHomP-B. MIT license. See LICENSE.
#pragma once

#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace chomp_b {

// Cells are numbered with faces before cofaces and the top cells last.
// cofaces(x, visit) must call visit(y) for higher cells y whose top
// stars cover the top star of x. Geometry and boundary identifications
// belong to the caller. Repeated visits are harmless. Work is linear
// in the number of cells plus the number of visits.
template<class Grade, class Cofaces>
std::vector<Grade> extend_minimum(std::size_t count,
                                  std::vector<Grade> const& top_grades,
                                  Cofaces cofaces) {
  if (top_grades.size() > count || (count && top_grades.empty()))
    throw std::invalid_argument("Inconsistent top cell count.");
  const auto first = count - top_grades.size();
  std::vector<Grade> grades(count);
  std::copy(top_grades.begin(), top_grades.end(), grades.begin() + first);
  for (std::size_t x = first; x > 0; ) {
    --x;
    bool assigned = false;
    cofaces(x, [&](std::size_t y) {
      if (y <= x || y >= count)
        throw std::out_of_range("A coface must be a later cell.");
      if (!assigned || grades[y] < grades[x]) grades[x] = grades[y];
      assigned = true;
    });
    if (!assigned) throw std::invalid_argument("A lower cell has no incident top cell.");
  }
  return grades;
}

} // namespace chomp_b
