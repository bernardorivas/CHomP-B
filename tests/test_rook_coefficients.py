"""Compare coefficients on the relative cubical chains of retained DSGRN grades."""

from collections import defaultdict

import pytest

import chomp_b as flow


def relative_chains(graded, grade):
    """Return the signed boundary of the sublevel at grade modulo earlier grades."""
    cells = graded.complex()
    dim = cells.dimension()
    # Keep the padded complex intact. A boundary vertex can belong to a
    # retained grade even when a top cell incident to it is in the fringe.
    basis = [[x for x in cells(d) if graded.value(x) == grade] for d in range(dim + 1)]
    counts = list(map(len, basis))
    boundary = [[] for _ in counts]
    for d in range(1, dim + 1):
        rows = {x: i for i, x in enumerate(basis[d - 1])}
        for col, x in enumerate(basis[d]):
            # Orient by increasing axes of extent. Use PyCHomP's actual
            # endpoints, including its flattened periodic identification.
            axes = [axis for axis in range(dim) if cells.cell_shape(x) & (1 << axis)]
            faces = []
            for k, axis in enumerate(axes):
                sign = (-1) ** k
                faces.extend([(cells.right(x, axis), sign), (cells.left(x, axis), -sign)])
            assert {y for y, _ in faces} == cells.boundary({x})
            for y, coeff in faces:
                assert graded.value(y) <= grade
                if graded.value(y) == grade:
                    boundary[d].append((rows[y], col, coeff))

    # Check the integral boundary square before reducing any coefficients.
    for d in range(2, dim + 1):
        lower = defaultdict(list)
        for i, j, a in boundary[d - 1]:
            lower[j].append((i, a))
        square = defaultdict(int)
        for j, k, b in boundary[d]:
            for i, a in lower[j]:
                square[i, k] += a * b
        assert not any(square.values())
    return counts, boundary


@pytest.mark.parametrize("spec, parameter_index, expected", [
    pytest.param("X :", 0, [(1, 0)], id="isolated"),
    pytest.param("X : X", 1, [(1, 0), (1, 0), (0, 1)], id="scalar-bistable"),
    pytest.param("X : Y : E\nY : X : E", 0, [(1, 0, 0), (1, 0, 0), (0, 1, 0)],
                 id="two-node-positive-feedback"),
    pytest.param("X : ~Y : E\nY : X : E", 0, [(1, 0, 0), (0, 0, 0)],
                 id="two-node-negative-feedback"),
    pytest.param("X : ~Z : E\nY : X : E\nZ : Y : E", 0, [(1, 1, 0, 0), (0, 0, 1, 0)],
                 id="three-node-cycle"),
])
def test_rook_coefficients(spec, parameter_index, expected):
    dsgrn = pytest.importorskip("DSGRN")
    pychomp = pytest.importorskip("pychomp")
    network = dsgrn.Network(spec, sink_threshold="none")
    parameter = dsgrn.ParameterGraph(network).parameter(parameter_index)
    graph, stg, graded = dsgrn.Blowup.ConleyMorseGraph(parameter, backend="python")
    cells = stg.complex()
    fringe_grade = graded.value(cells.size() - 1)
    assert {graded.value(x) for x in cells(cells.dimension()) if cells.rightfringe(x)} == {fringe_grade}
    assert fringe_grade not in graph.vertices()
    pychomp_counts = pychomp.ConnectionMatrix(graded).count()
    ordinary = flow.rook_from_dsgrn(graded)
    direct = flow.rook_from_graph(stg)
    assert ordinary.grades == direct.grades and ordinary.boundary == direct.boundary
    matrices = {p: ordinary.connection_matrix(p) for p in (2, 3, 5)}
    if hasattr(direct, "integral_by_grade"):
        local = direct.integral_by_grade()
        model = direct.integral_filtration()
        assert sorted(local) == model.levels
        for g, group in local.items():
            assert not any(group.torsion)
            assert group.smith_factors == model.interval(g, g).smith_factors
            for p, matrix in matrices.items():
                assert group.betti_mod(p) == matrix.betti_by_grade[g]
    assert {k: v for k, v in matrices[2].betti_by_grade.items() if any(v)} == pychomp_counts
    for d, grades in enumerate(ordinary.grades):
        assert grades == [graded.value(x) for x in cells(d) if not cells.rightfringe(x)]
    actual = []
    for grade in graph.vertices():
        counts, boundary = relative_chains(graded, grade)
        _, size, label = graph.vertex_label(grade)
        assert counts[-1] == size
        ranks = {p: tuple(flow.homology(counts, boundary, p).betti) for p in (2, 3, 5)}
        for p, result in matrices.items():
            assert tuple(result.betti_by_grade[grade]) == ranks[p]
        assert ranks[2] == tuple(pychomp_counts.get(grade, [0] * len(counts))) == label
        assert ranks[3] == ranks[5] == ranks[2]
        actual.append(ranks[2])
    assert sorted(actual) == sorted(expected)


def test_direct_graph_without_characteristic_two_reduction(monkeypatch):
    dsgrn = pytest.importorskip("DSGRN")
    pychomp = pytest.importorskip("pychomp")

    def unexpected(*args, **kwargs):
        pytest.fail("Unexpected call to the characteristic-two pipeline.")

    monkeypatch.setattr(pychomp, "ConnectionMatrix", unexpected)
    monkeypatch.setattr(dsgrn._dsgrn, "_rook_conley_morse", unexpected)
    grid = dsgrn.Blowup.CubicalBlowupGraph(
        num_thresholds=[1], labelling=[0, 0], backend="cpp")
    result = flow.rook_from_graph(grid).connection_matrix(5)
    assert result.counts == [2, 1]
    assert result.boundary[1] == [(0, 0, 1), (1, 0, 4)]


@pytest.mark.parametrize("backend", ["cpp", "chomp_b"])
def test_signed_scalar_connections(backend):
    dsgrn = pytest.importorskip("DSGRN")
    if backend == "cpp":
        pytest.importorskip("pychomp")
    graph, _, graded = dsgrn.Blowup.ConleyMorseGraph(
        num_thresholds=[1], labelling=[0, 0], backend=backend)
    chains = flow.rook_from_dsgrn(graded)
    cells = graded.complex()
    top = [graded.value(x) for x in cells(1)]
    direct = flow.rook_complex(cells.boxes(), top)
    assert chains.grades == direct.grades and chains.boundary == direct.boundary
    with pytest.raises(ValueError):
        flow.rook_from_dsgrn(graded, max_cells=cells.size() - 1)
    for prime in (2, 3, 5):
        matrix = chains.connection_matrix(prime)
        assert matrix.counts == [2, 1]
        assert matrix.boundary[1] == [(0, 0, 1), (1, 0, prime - 1)]
        source, = matrix.grades[1]
        assert set(matrix.grades[0]) == set(graph.adjacencies(source))
