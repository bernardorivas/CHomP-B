"""Search small DSGRN networks for torsion in the relative homology of each grade.

Run with DSGRN, pychomp2 and chomp_b installed. The default includes every
3D signed ring, every essential 4D signed ring, and several additional motifs.
Use --extended for all parameter nodes of every 4D signed ring, or --fields-only
to run the prime-field comparison without computing integral homology.
"""

import argparse
from collections import Counter
from itertools import product
from random import Random
from time import perf_counter

import chomp_b as flow
import DSGRN
import pychomp


def networks(extended):
    for dim in (3, 4):
        names = "XYZW"[:dim]
        suffix = " : E" if dim == 4 and not extended else ""
        for signs in product(("", "~"), repeat=dim):
            yield "\n".join(f"{x} : {signs[i]}{names[i - 1]}{suffix}"
                            for i, x in enumerate(names)), None
    for logic in ("X+Y", "(X)(Y)"):
        yield f"X : ~Z\nY : X\nZ : {logic}", None
    # Two independent feedback loops, then a product of scalar systems.
    yield "X : Y\nY : X\nZ : ~W\nW : Z", None
    yield "X : ~X\nY : Y\nZ : ~Z\nW : W", None
    # These larger graphs include a terminal node, mixed feedback and a
    # self-loop. Use a reproducible sample of parameter IDs in each.
    yield "X : ~Z\nY : X\nZ : X+Y\nW : Z", 16
    yield "X : ~Z\nY : X\nZ : W+Y\nW : Z", 16
    yield "X : Y+Z\nY : X\nZ : ~X\nW : Z", 16
    yield "X : Y+Z\nY : X\nZ : ~X\nW : ~W", 16


def check(parameter, parameter_index, stats, fields_only):
    graph, stg, graded = DSGRN.Blowup.ConleyMorseGraph(parameter, backend="cpp", level=3)
    cells = stg.complex()
    fringe = graded.value(cells.size() - 1)
    assert fringe not in graph.vertices()
    chains = flow.rook_from_graph(stg)
    matching = flow.rook_matching_from_graph(stg)
    counts = [Counter(group) for group in chains.grades]
    grades = set().union(*counts)
    # The entire fringe SCC disappears with the right-fringe cells.
    # An ordinary grade can survive with zero homology in every degree.
    assert fringe not in grades and graph.vertices() <= grades
    matrices = {p: chains.connection_matrix(p).betti_by_grade for p in (2, 3, 5)}
    for p, matrix in matrices.items():
        assert set(matrix) == grades
        assert matching.connection_matrix(p).betti_by_grade == matrix
        other, _, _ = DSGRN.Blowup.ConleyMorseGraph(parameter, backend="chomp_b", prime=p, level=3)
        assert all(tuple(matrix[v]) == other.vertex_label(v)[2] for v in other.vertices())
        if p == 2:
            assert other.vertices() == graph.vertices() and set(other.edges()) == set(graph.edges())
            assert all(other.vertex_label(v) == graph.vertex_label(v) for v in graph.vertices())
    reference = pychomp.ConnectionMatrix(graded).count()
    assert {v: b for v, b in matrices[2].items() if any(b)} == reference
    for v in graph.vertices():
        assert tuple(matrices[2][v]) == graph.vertex_label(v)[2]
    stats["parameters"] += 1
    stats["grades"] += len(grades)
    stats["retained"] += len(graph.vertices())
    stats["retained_zero"] += sum(not any(matrices[2][v]) for v in graph.vertices())
    stats["unretained"] += len(grades - graph.vertices())
    stats["field_differences"] += sum(
        matrices[2][v] != matrices[3][v] or matrices[2][v] != matrices[5][v]
        for v in grades)
    if fields_only:
        return

    integral = chains.integral_by_grade()
    reduced = matching.integral_by_grade()
    assert set(reduced) == grades
    assert set(integral) == grades
    for v, group in integral.items():
        assert group.smith_factors == reduced[v].smith_factors
        assert group.betti == reduced[v].betti
        # The universal coefficient formula uses p-torsion in this degree
        # and the preceding one. Check both the method and the field computation.
        ranks = group.boundary_ranks
        assert len(ranks) == len(counts) and ranks[0] == 0
        assert list(group.betti) == [
            count[v] - ranks[d] - (ranks[d + 1] if d + 1 < len(ranks) else 0)
            for d, count in enumerate(counts)]
        for p, matrix in matrices.items():
            torsion = [sum(f % p == 0 for f in factors) for factors in group.torsion]
            prediction = [b + terms + previous for b, terms, previous in
                          zip(group.betti, torsion, [0] + torsion)]
            assert prediction == list(group.betti_mod(p)) == matrix[v]
        if any(group.torsion):
            label = "retained" if v in graph.vertices() else "unretained"
            stats["torsion_" + label] += 1
            print("Torsion", label, "network", repr(parameter.network().specification()),
                  "parameter", parameter_index, "grade", v, "factors", group.torsion,
                  "wall labels", stg.labelling, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended", action="store_true")
    parser.add_argument("--fields-only", action="store_true")
    args = parser.parse_args()
    random = Random(1729)
    totals = {3: Counter(), 4: Counter()}
    start = perf_counter()
    for spec, sample in networks(args.extended):
        network = DSGRN.Network(spec, sink_threshold="none")
        pg = DSGRN.ParameterGraph(network)
        selected = range(pg.size()) if sample is None else sorted(random.sample(range(pg.size()), sample))
        stats = totals[network.size()]
        stats["networks"] += 1
        for i in selected:
            try:
                check(pg.parameter(i), i, stats, args.fields_only)
            except Exception as exc:
                raise RuntimeError(f"Failed network {spec!r}, parameter {i}") from exc
        print("Checked", repr(spec), len(selected), "of", pg.size(),
              "parameters", flush=True)
    for dim, stats in totals.items():
        print("Dimension", dim, dict(stats))
        if not args.fields_only:
            print("Torsion grades retained", stats["torsion_retained"],
                  "unretained", stats["torsion_unretained"])
    print(f"Elapsed {perf_counter() - start:.2f} s")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("This check requires Python assertions.")
    main()
