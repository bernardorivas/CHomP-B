// CHomP-B. MIT license. See LICENSE.
#pragma once

#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

namespace chomp_b {

struct CubicalCell {
  std::vector<std::int64_t> lower;
  // Bit j indicates a unit interval along axis j. All other axes are points.
  std::uint64_t extent;

  bool operator<(const CubicalCell& other) const {
    return std::tie(lower, extent) < std::tie(other.lower, other.extent);
  }
  bool operator==(const CubicalCell& other) const {
    return lower == other.lower && extent == other.extent;
  }
};

struct CubicalPair {
  // Index by degree, including degree zero and empty degrees through the
  // ambient dimension. Each row or column index is local to its degree.
  std::vector<std::size_t> counts;
  std::vector<std::vector<std::tuple<std::size_t, std::size_t, std::int64_t>>> boundary;
  std::vector<std::vector<CubicalCell>> cells;
};

namespace cubical_detail {

inline std::uint64_t full_extent(std::size_t dimension) {
  if (dimension > 64) throw std::invalid_argument("Cubical dimension exceeds 64.");
  if (dimension == 64) return (std::numeric_limits<std::uint64_t>::max)();
  return (std::uint64_t{1} << dimension) - 1;
}

inline const CubicalCell& as_cell(const CubicalCell& cell, std::uint64_t) {
  return cell;
}

inline CubicalCell as_cell(const std::vector<std::int64_t>& lower, std::uint64_t mask) {
  return {lower, mask};
}

inline std::size_t validate(const CubicalCell& cell, std::size_t dimension,
                            std::uint64_t mask) {
  if (cell.lower.size() != dimension)
    throw std::invalid_argument("Wrong number of cubical coordinates.");
  if (cell.extent & ~mask)
    throw std::invalid_argument("Cubical extent exceeds the ambient dimension.");
  std::size_t degree = 0;
  for (std::size_t j = 0; j < dimension; ++j) {
    if (!(cell.extent & (std::uint64_t{1} << j))) continue;
    if (cell.lower[j] == (std::numeric_limits<std::int64_t>::max)())
      throw std::overflow_error("Upper cubical coordinate exceeds int64_t.");
    ++degree;
  }
  return degree;
}

// Orient active axes in increasing order. The lower face of the first
// active axis has coefficient +1, as in CMGDB. No axis wraps.
template<class Visit>
void faces(const CubicalCell& cell, Visit visit) {
  std::int64_t sign = 1;
  for (std::size_t j = 0; j < cell.lower.size(); ++j) {
    const auto bit = std::uint64_t{1} << j;
    if (!(cell.extent & bit)) continue;
    CubicalCell face{cell.lower, cell.extent ^ bit};
    visit(face, sign);
    ++face.lower[j];
    visit(face, -sign);
    sign = -sign;
  }
}

struct Entry {
  bool relative = false;
  std::size_t index = 0;
};

template<class Generator>
CubicalPair build(std::size_t dimension, const std::vector<Generator>& generators,
                  const std::vector<Generator>& relative, std::size_t max_cells) {
  const auto mask = full_extent(dimension);
  std::vector<std::map<CubicalCell, Entry>> levels(dimension + 1);
  std::size_t count = 0;
  auto insert = [&](std::size_t d, const CubicalCell& cell) {
    if (levels[d].emplace(cell, Entry{}).second) {
      if (count == max_cells) throw std::length_error("Cubical closure exceeds max_cells.");
      ++count;
    }
  };
  for (const auto& generator : generators) {
    const auto& cell = as_cell(generator, mask);
    const auto d = validate(cell, dimension, mask);
    // Even one d-cell has 3^d distinct faces including itself. Reject
    // impossible requests before enumeration, without overflowing size_t.
    std::size_t required = 1;
    for (std::size_t k = 0; k < d; ++k) {
      if (required > max_cells / 3)
        throw std::length_error("Cubical closure exceeds max_cells.");
      required *= 3;
    }
    insert(d, cell);
  }
  // Each distinct cell is expanded once. Adjacent generators share faces.
  for (std::size_t d = dimension; d > 0; --d)
    for (const auto& item : levels[d])
      faces(item.first, [&](const CubicalCell& face, std::int64_t) { insert(d - 1, face); });

  for (const auto& generator : relative) {
    const auto& cell = as_cell(generator, mask);
    const auto d = validate(cell, dimension, mask);
    auto it = levels[d].find(cell);
    if (it == levels[d].end())
      throw std::invalid_argument("Relative cell is outside the ambient complex.");
    it->second.relative = true;
  }
  for (std::size_t d = dimension; d > 0; --d)
    for (const auto& item : levels[d])
      if (item.second.relative)
        faces(item.first, [&](const CubicalCell& face, std::int64_t) {
          levels[d - 1].at(face).relative = true;
        });

  CubicalPair result;
  result.counts.resize(dimension + 1);
  result.cells.resize(dimension + 1);
  result.boundary.resize(dimension + 1);
  for (std::size_t d = 0; d <= dimension; ++d) {
    for (auto& item : levels[d]) {
      if (item.second.relative) continue;
      item.second.index = result.cells[d].size();
      result.cells[d].push_back(item.first);
      if (d == 0) continue;
      faces(item.first, [&](const CubicalCell& face, std::int64_t sign) {
        const auto& row = levels[d - 1].at(face);
        if (!row.relative)
          result.boundary[d].emplace_back(row.index, item.second.index, sign);
      });
    }
    result.counts[d] = result.cells[d].size();
  }
  return result;
}

} // namespace cubical_detail

// Build C_*(X,A;Z) for ordinary unit cubes, with no periodic identifications.
// Each argument generates its closure. Shared faces and duplicates are counted
// once. A must be a subcomplex of X. max_cells bounds the number of distinct
// cells in X before removing A, including all faces. It is not a byte limit.
// Cells in each degree are ordered lexicographically by (lower, extent).
inline CubicalPair cubical_pair(
    std::size_t dimension, const std::vector<std::vector<std::int64_t>>& cubes,
    const std::vector<std::vector<std::int64_t>>& relative = {},
    std::size_t max_cells = 1000000) {
  return cubical_detail::build(dimension, cubes, relative, max_cells);
}

// The same construction from generators of arbitrary degree. For example,
// the four edges of a square generate its boundary as the relative complex.
inline CubicalPair cubical_cell_pair(
    std::size_t dimension, const std::vector<CubicalCell>& cells,
    const std::vector<CubicalCell>& relative = {}, std::size_t max_cells = 1000000) {
  return cubical_detail::build(dimension, cells, relative, max_cells);
}

} // namespace chomp_b
