"""Check the shared primitives against the actual graph and complex interfaces."""

from importlib.util import find_spec

import pytest

import chomp_b as flow


@pytest.mark.parametrize("prune", [False, True])
@pytest.mark.parametrize("counts,labels", [
    ([0], [0]),
    ([1], [0, 0]),
    ([1, 1], [0] * 4),
    ([1, 0, 2], [6, 47, 5, 24, 38, 6]),
    ([1, 1, 1], [8, 16, 42, 32, 4, 21, 2, 1]),
])
def test_dsgrn_rook_grading(counts, labels, prune):
    dsgrn = pytest.importorskip("DSGRN")
    options = dict(num_thresholds=counts, labelling=labels, prune_grad=prune)
    has_reference = find_spec("pychomp") is not None
    backend = "python" if has_reference else "chomp_b"
    reference, graph, grading = dsgrn.Blowup.ConleyMorseGraph(**options, backend=backend)
    cells = graph.complex()
    start = cells.size() - cells.size(cells.dimension())
    adjacency = graph.adjacency_lists()
    rows = [[v - start for v in adjacency.get(u, ())] for u in range(start, cells.size())]
    comp = flow.flow_components(rows)
    assert comp.grade == [grading.value(i) for i in range(start, cells.size())]
    lower = [list(cells.coboundary({i})) for i in range(start)]
    grades = flow.extend_minimum(lower, comp.grade)
    assert grades == [grading.value(i) for i in cells]
    # The application decides which vertices survive Conley and gradient pruning.
    selected = reference.vertices()
    covers = comp.restrict([v in selected for v in range(len(comp.dag))]).covers
    edges = {(v, u) for v in selected for u in covers[v]}
    assert edges == set(reference.edges())
    for backend in (("cpp", "chomp_b", "flow") if has_reference else ("flow",)):
        native, _, native_grading = dsgrn.Blowup.ConleyMorseGraph(**options, backend=backend)
        assert native.vertices() == selected and set(native.edges()) == edges
        assert all(native.vertex_label(v) == reference.vertex_label(v) for v in selected)
        assert grades == [native_grading.value(i) for i in cells]


@pytest.mark.parametrize("depth", [4, 8, 10, 12])
def test_cmgdb_uniform_morse_graph(depth):
    cmgdb = pytest.importorskip("CMGDB")
    calls = 0

    def box_map(rect):
        nonlocal calls
        calls += 1
        return cmgdb.BoxMap(lambda x: [t / (2 - t) for t in x], rect, padding=False)

    # The returned CSR and the transition graph describe the same level here.
    model = cmgdb.Model(depth, depth, depth, 10000, [0.0, 0.0], [1.2, 1.2], box_map)
    mg, graph = cmgdb.ComputeMorseGraph(model, cache_map_graph=True, cache_transition_graph=True)
    before = calls
    comp = flow.csr_components(*graph.csr_view())
    assert calls == before
    by_grade = [set() for _ in comp.dag]
    for vertex, grade in enumerate(comp.grade):
        by_grade[grade].add(vertex)
    retained = [i for i, recurrent in enumerate(comp.recurrent) if recurrent]
    assert len(retained) == mg.num_vertices()
    covers = comp.restrict(comp.recurrent).covers
    for i, grade in enumerate(retained):
        assert by_grade[grade] == set(mg.morse_set(i))
        assert set(covers[grade]) == {retained[j] for j in mg.adjacencies(i)}
