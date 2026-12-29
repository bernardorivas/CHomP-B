// Compile with a C++14 compiler and the shared include directory on the include path.
#include <chomp_b/Components.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>

namespace {

using chomp_b::RootOrder;
using Vertex = std::size_t;
using Row = std::vector<Vertex>;
using Graph = std::vector<Row>;
using Iterator = Row::const_reverse_iterator;

void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

struct Component {
    Row members;
    bool recurrent;
};

// On small graphs, compute mutual reachability independently of DFS.
// Components close in the order their first-discovered members finish.
// Within each component the stack pops in reverse discovery order.
std::vector<Component> reference(const Graph& graph, RootOrder order) {
    const Vertex n = graph.size();
    std::vector<std::vector<bool>> reach(n, std::vector<bool>(n));
    for (Vertex source = 0; source < n; ++source) {
        Row queue{source};
        reach[source][source] = true;
        for (Vertex i = 0; i < queue.size(); ++i) {
            for (Vertex target : graph[queue[i]]) {
                if (!reach[source][target]) {
                    reach[source][target] = true;
                    queue.push_back(target);
                }
            }
        }
    }

    Row discovery, finish;
    std::vector<bool> visited(n);
    auto visit = [&](auto&& self, Vertex v) -> void {
        if (visited[v]) return;
        visited[v] = true;
        discovery.push_back(v);
        for (auto it = graph[v].rbegin(); it != graph[v].rend(); ++it)
            self(self, *it);
        finish.push_back(v);
    };
    for (Vertex i = 0; i < n; ++i)
        visit(visit, order == RootOrder::ascending ? i : n - i - 1);

    std::vector<Component> result;
    for (Vertex root : finish) {
        // Only the first vertex discovered in each SCC is its DFS root.
        auto earliest = std::find_if(discovery.begin(), discovery.end(), [&](Vertex v) {
            return reach[root][v] && reach[v][root];
        });
        if (*earliest != root) continue;
        Row members;
        for (auto it = discovery.rbegin(); it != discovery.rend(); ++it) {
            const Vertex v = *it;
            if (reach[root][v] && reach[v][root]) {
                members.push_back(v);
            }
        }
        const Row& targets = graph[root];
        bool recurrent = members.size() > 1 ||
                         std::find(targets.begin(), targets.end(), root) != targets.end();
        result.push_back({members, recurrent});
    }
    return result;
}

// A compressed sparse row view with stable storage and no operator[].
struct CsrRow {
    const std::uint32_t* data;
    Vertex count;
    Vertex size() const { return count; }
    const std::uint32_t* begin() const { return data; }
};

struct CsrGraph {
    std::vector<std::uint32_t> targets;
    std::vector<CsrRow> rows;

    explicit CsrGraph(const Graph& graph) {
        Vertex count = 0;
        for (const auto& row : graph) count += row.size();
        targets.reserve(count + 1);
        targets.push_back(0);
        for (const auto& row : graph) {
            rows.push_back({targets.data() + targets.size(), row.size()});
            for (Vertex v : row) targets.push_back(static_cast<std::uint32_t>(v));
        }
    }
};

template<class Rows>
void verify_stream(const Rows& rows, RootOrder order, const std::vector<Component>& expected) {
    Vertex next = 0;
    auto row = [&](Vertex v) -> const typename Rows::value_type& { return rows.at(v); };
    auto emit = [&](Iterator first, Iterator last, bool recurrent) {
        require(next < expected.size(), "Unexpected component");
        const auto& component = expected[next++];
        require(std::equal(first, last, component.members.begin(), component.members.end()),
                "Wrong component or pop order");
        require(recurrent == component.recurrent, "Wrong recurrence flag");
    };
    chomp_b::for_each_component(rows.size(), row, emit, order);
    require(next == expected.size(), "Missing component");
}

void verify_graph(const Graph& graph) {
    CsrGraph csr(graph);
    for (auto order : {RootOrder::ascending, RootOrder::descending}) {
        const auto expected = reference(graph, order);
        verify_stream(graph, order, expected);
        verify_stream(csr.rows, order, expected);

        Row grade(graph.size());
        for (Vertex i = 0; i < expected.size(); ++i)
            for (Vertex v : expected[i].members) grade[v] = i;

        Graph dag(expected.size());
        for (Vertex i = 0; i < expected.size(); ++i) {
            for (Vertex v : expected[i].members) {
                for (Vertex w : graph[v]) {
                    if (grade[w] != i) dag[i].push_back(grade[w]);
                }
            }
            auto& row = dag[i];
            std::sort(row.begin(), row.end());
            row.erase(std::unique(row.begin(), row.end()), row.end());
        }

        auto actual = chomp_b::flow_components(graph, order);
        auto compact = chomp_b::condense(graph.size(), [&](Vertex v) {
            return csr.rows.at(v);
        }, order);
        require(compact.grade == actual.grade && compact.dag == actual.dag &&
                compact.recurrent == actual.recurrent, "CSR condensation differs");
        require(actual.grade == grade, "Wrong component numbering");
        require(actual.dag.size() == dag.size(), "Wrong condensation size");
        require(actual.recurrent.size() == dag.size(), "Wrong recurrence vector size");
        for (Vertex i = 0; i < dag.size(); ++i) {
            require(actual.recurrent[i] == expected[i].recurrent, "Wrong component recurrence");
            auto& row = actual.dag[i];
            for (Vertex target : row) require(target < i, "Wrong topological order");
            std::sort(row.begin(), row.end());
            require(row == dag[i], "Missing, extra or duplicate condensation edge");
        }
        if (order == RootOrder::descending) {
            auto defaults = chomp_b::flow_components(graph);
            require(defaults.grade == grade, "Wrong default root order");
            for (auto& row : defaults.dag) std::sort(row.begin(), row.end());
            require(defaults.dag == dag, "Wrong default condensation");
        }
    }
}

void exhaustive_graphs() {
    // Include every possible loop and directed edge on up to four vertices.
    for (Vertex n = 0; n <= 4; ++n) {
        for (unsigned mask = 0; mask < (1u << (n * n)); ++mask) {
            Graph graph(n);
            for (Vertex v = 0; v < n; ++v)
                for (Vertex w = 0; w < n; ++w)
                    if (mask & (1u << (v * n + w))) graph[v].push_back(w);
            verify_graph(graph);
        }
    }
}

void ordered_multigraphs() {
    verify_graph({{1, 3, 1, 2}, {0, 1}, {1, 3}, {2}, {}, {4, 4}, {6, 6}});
    verify_graph({{0, 0}, {}, {1, 0, 1, 0}, {0, 1, 0, 1}});
    std::mt19937 random(173);
    for (Vertex trial = 0; trial < 1000; ++trial) {
        const Vertex n = 1 + random() % 64;
        Graph graph(n);
        for (auto& row : graph) {
            const Vertex degree = random() % (trial % 2 == 0 ? 4 : 2 * n);
            for (Vertex i = 0; i < degree; ++i) row.push_back(random() % n);
        }
        verify_graph(graph);
    }
    Graph dense(128);
    for (auto& row : dense) {
        for (Vertex v = 0; v < dense.size(); ++v) row.push_back(v);
        std::shuffle(row.begin(), row.end(), random);
    }
    verify_graph(dense);
}

template<class Action>
void expect_invalid_target(Action action) {
    try {
        action();
    } catch (const std::out_of_range&) {
        return;
    }
    throw std::runtime_error("Invalid target accepted");
}

void malformed_graphs() {
    const Vertex maximum = std::numeric_limits<Vertex>::max();
    for (const Graph& graph : std::vector<Graph>{{{1}}, {{1}, {0, 2}}, {{maximum}, {}}}) {
        for (auto order : {RootOrder::ascending, RootOrder::descending}) {
            expect_invalid_target([&] { chomp_b::flow_components(graph, order); });
            expect_invalid_target([&] {
                auto row = [&](Vertex v) -> const Row& { return graph.at(v); };
                chomp_b::for_each_component(
                    graph.size(), row, [](Iterator, Iterator, bool) {}, order);
            });
        }
    }
}

void long_chain_and_cycle() {
    const Vertex n = 500000;
    Graph graph(n);
    for (Vertex v = 1; v < n; ++v) graph[v - 1].push_back(v);
    auto row = [&](Vertex v) -> const Row& { return graph.at(v); };
    for (auto order : {RootOrder::ascending, RootOrder::descending}) {
        Vertex remaining = n;
        chomp_b::for_each_component(n, row, [&](Iterator first, Iterator last, bool recurrent) {
            require(remaining > 0 && last - first == 1 && *first == --remaining && !recurrent,
                    "Wrong singleton on long path");
        }, order);
        require(remaining == 0, "Incomplete long path");
    }
    graph.back().push_back(0);
    for (auto order : {RootOrder::ascending, RootOrder::descending}) {
        Vertex count = 0;
        chomp_b::for_each_component(n, row, [&](Iterator first, Iterator last, bool recurrent) {
            require(++count == 1 && recurrent && static_cast<Vertex>(last - first) == n,
                    "Wrong long cycle");
            Vertex v = order == RootOrder::ascending ? n - 1 : n - 2;
            for (; first != last; ++first) {
                require(*first == v, "Wrong long cycle pop order");
                v = v ? v - 1 : n - 1;
            }
        }, order);
        require(count == 1, "Missing long cycle");
    }
}

} // namespace

int main() {
    try {
        exhaustive_graphs();
        ordered_multigraphs();
        malformed_graphs();
        long_chain_and_cycle();
        std::cout << "Flow component tests passed\n";
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
