// CHomP-B. MIT license. See LICENSE.
// Source of the vendored copies in DSGRN and CMGDB.
#pragma once

#include <algorithm>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

namespace chomp_b {

enum class RootOrder { ascending, descending };

// Iterative Tarjan decomposition of vertices 0..count-1. row(v) returns
// a stable random-access range with size() and begin(). It may be queried
// again after a child returns. Do not use this interface for a stateful map
// or a lazy graph that would recompute a row on every visit.
//
// Visit targets last to first in both modes. emit(first, last, recurrent)
// sees the members in stack pop order, with the DFS root last. The range is
// valid only during this call. All components are emitted, sinks first.
template<class Row, class Consumer>
void for_each_component(std::size_t count, Row row, Consumer emit,
                        RootOrder order = RootOrder::descending) {
  using Vertex = std::size_t;
  const Vertex unseen = (std::numeric_limits<Vertex>::max)();
  // The value count marks a closed component. Both sentinels exceed
  // every preorder number, so closed neighbors cannot lower a lowlink.
  std::vector<Vertex> index(count, unseen), active;
  struct Frame {
    Vertex vertex, remaining, low;
  };
  std::vector<Frame> dfs;
  Vertex next = 0;
  auto discover = [&](Vertex v) {
    index[v] = next++;
    active.push_back(v);
    dfs.push_back({v, row(v).size(), index[v]});
  };

  for (Vertex i = 0; i < count; ++i) {
    const Vertex root = order == RootOrder::ascending ? i : count - i - 1;
    if (index[root] != unseen) continue;
    discover(root);
    while (!dfs.empty()) {
      auto& frame = dfs.back();
      const Vertex v = frame.vertex;
      auto&& targets = row(v);
      Vertex child = unseen;
      while (frame.remaining) {
        const Vertex w = static_cast<Vertex>(targets.begin()[--frame.remaining]);
        if (w >= count) throw std::out_of_range("Invalid flow graph vertex.");
        if (index[w] == unseen) {
          child = w;
          break;
        }
        frame.low = std::min(frame.low, index[w]);
      }
      if (child != unseen) {
        discover(child);
        continue;
      }
      const Vertex low = frame.low;
      dfs.pop_back();
      if (!dfs.empty()) dfs.back().low = std::min(dfs.back().low, low);
      if (low != index[v]) continue;

      Vertex first = active.size();
      do {
        index[active[--first]] = count;
      } while (active[first] != v);
      const Vertex length = active.size() - first;
      bool recurrent = length > 1;
      if (!recurrent) {
        for (Vertex j = 0; j < targets.size(); ++j)
          if (static_cast<Vertex>(targets.begin()[j]) == v) {
            recurrent = true;
            break;
          }
      }
      emit(active.crbegin(), active.crbegin() + length, recurrent);
      active.resize(first);
    }
  }
}

struct FlowComponents {
  // All SCCs, including transient singletons. Each condensation edge
  // goes from a larger grade to a smaller grade.
  std::vector<std::size_t> grade;
  std::vector<std::vector<std::size_t>> dag;
  std::vector<bool> recurrent;
};

template<class Row>
FlowComponents condense(std::size_t count, Row row, RootOrder order = RootOrder::descending) {
  using Vertex = std::size_t;
  using Iterator = std::vector<Vertex>::const_reverse_iterator;
  FlowComponents result;
  result.grade.assign(count, count);
  std::vector<Vertex> seen(count, count);
  for_each_component(count, row, [&](Iterator first, Iterator last, bool recurrent) {
    const Vertex grade = result.dag.size();
    for (auto it = first; it != last; ++it) result.grade[*it] = grade;
    result.dag.emplace_back();
    result.recurrent.push_back(recurrent);
    auto& outgoing = result.dag.back();
    for (auto it = first; it != last; ++it) {
      auto&& targets = row(*it);
      for (Vertex j = 0; j < targets.size(); ++j) {
        const Vertex w = static_cast<Vertex>(targets.begin()[j]);
        const Vertex target = result.grade[w];
        if (target == count) throw std::logic_error("Unclosed successor in condensation.");
        if (target != grade && seen[target] != grade) {
          seen[target] = grade;
          outgoing.push_back(target);
        }
      }
    }
  }, order);
  return result;
}

inline FlowComponents flow_components(
    std::vector<std::vector<std::size_t>> const& adjacency,
    RootOrder order = RootOrder::descending) {
  return condense(adjacency.size(), [&](std::size_t v) -> std::vector<std::size_t> const& {
    return adjacency[v];
  }, order);
}

} // namespace chomp_b
