// CHomP-B. MIT license. See LICENSE.
#pragma once

#include <algorithm>
#include <cstddef>
#include <functional>
#include <stdexcept>
#include <vector>

namespace chomp_b {

struct RestrictedOrder {
  // Indexed by original grade. Omitted grades have no covers and rank zero.
  std::vector<std::vector<std::size_t>> covers;
  std::vector<std::size_t> rank;
};

// Restrict reachability to the selected vertices of a condensation
// graph and return its transitive reduction. Simply deleting unselected
// vertices would lose paths. All edges must go to smaller grades.
inline RestrictedOrder restrict_order(
    std::vector<std::vector<std::size_t>> const& dag,
    std::vector<bool> const& retained) {
  using Index = std::size_t;
  const Index count = dag.size();
  if (retained.size() != count) throw std::invalid_argument("Wrong selection size.");
  for (Index v = 0; v < count; ++v)
    for (Index u : dag[v])
      if (u >= v) throw std::invalid_argument("Expected reverse topological SCC grades.");

  RestrictedOrder result;
  result.covers.resize(count);
  result.rank.resize(count);
  std::vector<Index> seen(count, count), covered(count, count);
  std::vector<Index> stack, candidates;
  for (Index v = 0; v < count; ++v) {
    if (!retained[v]) continue;
    // Stop at the first retained grade on each path.
    candidates.clear();
    stack.assign(dag[v].begin(), dag[v].end());
    while (!stack.empty()) {
      Index u = stack.back();
      stack.pop_back();
      if (seen[u] == v) continue;
      seen[u] = v;
      if (retained[u]) candidates.push_back(u);
      else stack.insert(stack.end(), dag[u].begin(), dag[u].end());
    }
    // Higher candidates come first. Mark all their reachable lower
    // candidates via the covers already computed on earlier grades.
    std::sort(candidates.begin(), candidates.end(), std::greater<Index>());
    for (Index u : candidates) {
      if (covered[u] == v) continue;
      result.covers[v].push_back(u);
      result.rank[v] = std::max(result.rank[v], result.rank[u] + 1);
      if (u == candidates.back()) break;
      stack.assign(result.covers[u].begin(), result.covers[u].end());
      while (!stack.empty()) {
        Index w = stack.back();
        stack.pop_back();
        if (w < candidates.back() || covered[w] == v) continue;
        covered[w] = v;
        stack.insert(stack.end(), result.covers[w].begin(), result.covers[w].end());
      }
    }
  }
  return result;
}

} // namespace chomp_b
