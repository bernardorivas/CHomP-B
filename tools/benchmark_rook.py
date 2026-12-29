"""Benchmark the six cases in DSGRN/native-conley-morse.md at parameter zero.

Pin the process externally, for example with
taskset -c 2 python tools/benchmark_rook.py --algebra --json results.json
"""

import argparse
import gc
import json
import os
import platform
import sys
from importlib.metadata import version
from itertools import permutations
from statistics import median
from time import perf_counter_ns

import DSGRN as D
import chomp_b as flow


def cycle(size):
    names = "XYZWV"[:size]
    return "\n".join(f"{x} : {'~' if i == 0 else ''}{names[i - 1]} : E"
                     for i, x in enumerate(names))


CASES = [
    ("self-activation", 150, "X : X : E"),
    ("cycle-2", 60, cycle(2)),
    ("cycle-3", 10, cycle(3)),
    ("terminal", 10, "X : Y : E\nY : ~X : E\nZ : (X)(~Y) : E"),
    ("cycle-4", 2, cycle(4)),
    ("cycle-5", 1, cycle(5)),
]
BACKENDS = ("python", "cpp", "chomp_b")


def check_graph(reference, candidate):
    graph, stg, graded = reference
    other, other_stg, other_graded = candidate
    assert graph.vertices() == other.vertices()
    assert set(graph.edges()) == set(other.edges())
    for v in graph.vertices():
        assert graph.vertex_label(v) == other.vertex_label(v)
        assert graph.adjacencies(v) == other.adjacencies(v)
    for u, v in graph.edges():
        assert graph.edge_label(u, v) == other.edge_label(u, v)
    assert stg.labelling == other_stg.labelling
    rows, other_rows = stg.adjacency_lists(), other_stg.adjacency_lists()
    assert rows.keys() == other_rows.keys()
    assert all(tuple(row) == tuple(other_rows[v]) for v, row in rows.items())
    cells, other_cells = graded.complex(), other_graded.complex()
    assert cells.boxes() == other_cells.boxes() and cells.size() == other_cells.size()
    assert all(graded.value(i) == other_graded.value(i) for i in cells)


def measure(name, calls, functions):
    # Balance positions across the six batches. Drop each complete result
    # inside the timer, including the final call of each batch.
    orders = list(permutations(functions))
    orders *= 6 // len(orders)
    samples = {key: [] for key in functions}
    for order in orders:
        for key in order:
            run = functions[key]
            gc.collect()
            start = perf_counter_ns()
            for _ in range(calls):
                result = run()
                del result
            samples[key].append((perf_counter_ns() - start) / calls / 1e6)
    times = {key: median(values) for key, values in samples.items()}
    target = next(reversed(functions))
    speedups = {f"{key}/{target}": value / times[target]
                for key, value in times.items() if key != target}
    print(f"{name:22}", *(f"{key} {value:.4f} ms" for key, value in times.items()),
          *(f"{key} {value:.2f}x" for key, value in speedups.items()), flush=True)
    return dict(orders=orders, samples_ms=samples, median_ms=times, speedups=speedups)


def check_integral(a, b):
    assert a.levels == b.levels
    # Unit cancellations can change the residual basis. Compare invariants
    # of the original intervals, including grades with no surviving cells.
    intervals = [(g, g) for g in a.levels]
    if a.levels:
        intervals.append((a.levels[0], a.levels[-1]))
    for lo, hi in intervals:
        left, right = a.interval(lo, hi), b.interval(lo, hi)
        assert left.betti == right.betti and left.smith_factors == right.smith_factors


def algebra(name, calls, reference, boxes, top):
    graph, _, _ = reference
    builders = {"direct": flow.rook_complex, "matching": flow.rook_matching}
    methods = {"F2": 2, "F3": 3, "F5": 5}
    if hasattr(flow.RookComplex, "integral_filtration"):
        methods["Z"] = None
    results = {}
    for field, prime in methods.items():
        def run(build, prime=prime):
            chains = build(boxes, top)
            return chains.integral_filtration() if prime is None else chains.connection_matrix(prime)

        functions = {key: lambda build=build: run(build) for key, build in builders.items()}
        direct, matching = (f() for f in functions.values())
        if prime is None:
            check_integral(direct, matching)
        else:
            # Different bases can give different entries in a connection matrix.
            assert direct.betti_by_grade == matching.betti_by_grade
            if prime == 2:
                for v in graph.vertices():
                    assert tuple(direct.betti_by_grade[v]) == graph.vertex_label(v)[2]
        del direct, matching
        results[field] = measure(f"{name} {field}", calls, functions)
    return results


def benchmark(case, include_algebra):
    name, calls, spec = case
    network = D.Network(spec, sink_threshold="none")
    parameter = D.ParameterGraph(network).parameter(0)
    functions = {key: lambda backend=key: D.Blowup.ConleyMorseGraph(
        parameter, backend=backend, level=3, prune_grad=True) for key in BACKENDS}
    reference = functions["python"]()
    for key in BACKENDS[1:]:
        check_graph(reference, functions[key]())
    graded = reference[2]
    cells = graded.complex()
    boxes = list(cells.boxes())
    top = [graded.value(i) for i in cells(len(boxes))]
    result = dict(name=name, spec=spec, calls_per_batch=calls, boxes=boxes,
                  padded_cells=cells.size(), top_cells=len(top))
    result["graph"] = measure(name, calls, functions)
    matching = flow.rook_matching(boxes, top)
    result["critical_counts"] = list(map(len, matching.grades))
    result["pairs_by_degree"] = list(map(len, matching.pair_grades))
    del matching
    if include_algebra:
        result["algebra"] = algebra(name, calls, reference, boxes, top)
    return result


def memory(case, backend):
    """Measure the high-water mark for one complete call in a fresh Linux process."""
    import resource

    name, _, spec = case
    network = D.Network(spec, sink_threshold="none")
    parameter = D.ParameterGraph(network).parameter(0)
    gc.collect()
    before = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    result = D.Blowup.ConleyMorseGraph(parameter, backend=backend, level=3, prune_grad=True)
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print(f"{name} {backend} peak {peak / 1024:.2f} MiB, increase {(peak - before) / 1024:.2f} MiB")
    return dict(name=name, backend=backend, initial_peak_kib=before,
                peak_kib=peak, vertices=len(result[0].vertices()))


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled to check backend parity.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=int, choices=range(1, 7), action="append",
                        help="Select a case by table row, repeatable. Default is all six.")
    parser.add_argument("--algebra", action="store_true",
                        help="Also time construction and reduction from boxes and top grades.")
    parser.add_argument("--memory", choices=BACKENDS,
                        help="Measure peak RSS on Linux for one --case and backend, without timing.")
    parser.add_argument("--json", metavar="PATH", help="Save all batch timings to a new JSON file.")
    args = parser.parse_args()
    indices = args.case or range(1, 7)
    data = dict(python=sys.version, platform=platform.platform(),
                affinity=sorted(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else None,
                packages={name: version(name) for name in ("DSGRN", "pychomp2", "chomp-b")},
                parameter=0, level=3, prune_grad=True, sink_threshold="none")
    if args.memory:
        if not sys.platform.startswith("linux") or len(indices) != 1 or args.algebra:
            parser.error("--memory requires Linux and one --case without --algebra.")
        data["cases"] = [memory(CASES[indices[0] - 1], args.memory)]
    else:
        data["cases"] = [benchmark(CASES[i - 1], args.algebra) for i in indices]
    if args.json:
        with open(args.json, "x", encoding="utf-8") as out:
            json.dump(data, out, indent=2)
            out.write("\n")


if __name__ == "__main__":
    main()
