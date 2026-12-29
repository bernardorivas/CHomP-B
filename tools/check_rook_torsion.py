"""Check integral homology on all distinct interval quotients after unit cancellations."""

import argparse
from collections import Counter
from itertools import combinations_with_replacement
from math import prod
from random import Random

import chomp_b as flow
import DSGRN as D

from check_network_torsion import networks
from check_rook_fields import intervals, wall_grids
from check_wall_labels import masks


def check(graph, stats, compare):
    chains = flow.rook_from_graph(graph)
    model = chains.integral_filtration()
    levels = model.active_grades
    stats["graphs"] += 1
    stats["grades"] += len(model.levels)
    stats["active_grades"] += len(levels)
    # A gap with no reduced cell changes neither the interval homology
    # nor its torsion. Every nonempty reduced quotient occurs on this list.
    references = {}
    if compare:
        for p in (2, 3, 5):
            matrix = chains.connection_matrix(p)
            assert {grade for row in matrix.grades for grade in row} <= set(levels)
            references[p] = intervals(matrix.grades, matrix.boundary, p, levels)
    for a, b in combinations_with_replacement(levels, 2):
        group = model.interval(a, b)
        stats["intervals"] += 1
        for prime, reference in references.items():
            assert group.betti_mod(prime) == reference[a, b], (a, b, prime)
        if any(group.torsion):
            stats["with_torsion"] += 1
            print("Torsion", group.torsion, "interval", (a, b),
                  "thresholds", graph.num_thresholds, "masks", graph.labelling, flush=True)


def wall_search(extended, sample, compare):
    random = Random(20261229)
    stats = Counter()
    grids = [[1, 1, 1], [2, 2, 2], [1, 1, 1, 1]] if sample else wall_grids(extended)
    for counts in grids:
        codes = None
        if sample:
            size = prod(k + 1 for k in counts)
            bits = 2 * sum(size // (k + 1) * k for k in counts)
            codes = (random.getrandbits(bits) for _ in range(sample))
        for labels in masks(counts, codes):
            graph = D.Blowup.CubicalBlowupGraph(
                num_thresholds=counts, labelling=labels, level=3, backend="cpp")
            check(graph, stats, compare)
        print("Checked threshold counts", counts, dict(stats), flush=True)
    return stats


def network_search(extended, compare):
    stats = Counter()
    random = Random(1729)
    for spec, sample in networks(extended):
        pg = D.ParameterGraph(D.Network(spec, sink_threshold="none"))
        selected = range(pg.size()) if sample is None else sorted(random.sample(range(pg.size()), sample))
        for i in selected:
            graph = D.Blowup.CubicalBlowupGraph(parameter=pg.parameter(i), level=3, backend="cpp")
            check(graph, stats, compare)
        print("Checked", repr(spec), dict(stats), flush=True)
    return stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended", action="store_true")
    parser.add_argument("--compare-fields", action="store_true",
                        help="Check every interval against reductions over 2, 3 and 5.")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--networks", action="store_true",
                      help="Use the network and parameter choices in check_network_torsion.py.")
    mode.add_argument("--sample", type=int, metavar="N",
                      help="Sample N inward labelings per larger 3D and 4D grid with replacement.")
    args = parser.parse_args()
    if args.sample is not None and args.sample < 1:
        parser.error("Sample count must be positive.")
    if args.networks:
        stats = network_search(args.extended, args.compare_fields)
    else:
        stats = wall_search(args.extended, args.sample, args.compare_fields)
    print("Total", dict(stats), "intervals with torsion", stats["with_torsion"])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("This check requires Python assertions.")
    main()
