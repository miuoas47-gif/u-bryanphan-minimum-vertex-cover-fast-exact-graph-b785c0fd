#!/usr/bin/env python3
"""Self-tests: brute-force optimality on small graphs, format parsing,
determinism of the entrypoint, and timing sanity on larger instances."""
import itertools
import os
import random
import subprocess
import sys
import tempfile
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import main as solver


def brute(n, edges):
    best = n + 1
    for r in range(n + 1):
        for combo in itertools.combinations(range(n), r):
            s = set(combo)
            if all(u in s or v in s for u, v in edges):
                return r
    return best


def check(n, edges, label):
    cover = solver.minimum_vertex_cover(n, edges)
    s = set(cover)
    assert len(cover) == len(s), (label, "duplicate in cover")
    assert all(0 <= v < n for v in cover), (label, "label out of range")
    assert all(u in s or v in s for u, v in edges), (label, "not a cover", n, edges, cover)
    opt = brute(n, edges)
    assert len(cover) == opt, (label, "not optimal", n, edges, cover, opt)
    return 1


def structured():
    count = 0
    count += check(0, [], "empty0")
    count += check(5, [], "empty5")
    count += check(1, [(0, 0)], "selfloop")
    count += check(4, [(0, 0), (1, 2), (2, 3)], "selfloop+path")
    for n in range(1, 11):
        count += check(n, [(i, j) for i in range(n) for j in range(i + 1, n)], f"K{n}")
        count += check(n, [(i, i + 1) for i in range(n - 1)], f"P{n}")
        if n >= 3:
            count += check(n, [(i, (i + 1) % n) for i in range(n)], f"C{n}")
    # bipartite complete K_{a,b}
    for a in range(1, 6):
        for b in range(1, 6):
            edges = [(i, a + j) for i in range(a) for j in range(b)]
            count += check(a + b, edges, f"K{a},{b}")
    # disconnected: triangle + square + isolated + edge
    edges = [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 6), (6, 3), (8, 9)]
    count += check(11, edges, "disconnected")
    # multi-edges
    count += check(3, [(0, 1), (0, 1), (1, 0), (1, 2), (1, 2)], "multi")
    # Petersen graph (optimum 6)
    pet = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0),
           (5, 7), (7, 9), (9, 6), (6, 8), (8, 5),
           (0, 5), (1, 6), (2, 7), (3, 8), (4, 9)]
    count += check(10, pet, "petersen")
    assert len(solver.minimum_vertex_cover(10, pet)) == 6
    return count


def random_small(trials=600):
    rng = random.Random(20261214)
    count = 0
    for t in range(trials):
        n = rng.randint(0, 14)
        p = rng.choice([0.1, 0.25, 0.5, 0.75, 0.9])
        edges = [(i, j) for i in range(n) for j in range(i + 1, n)
                 if rng.random() < p]
        if n and rng.random() < 0.15:
            edges.append((rng.randrange(n),) * 2)  # self-loop
        count += check(n, edges, f"random{t}")
    # random bipartite
    for t in range(150):
        a, b = rng.randint(1, 8), rng.randint(1, 8)
        edges = [(i, a + j) for i in range(a) for j in range(b)
                 if rng.random() < 0.4]
        count += check(a + b, edges, f"bip{t}")
    return count


def formats():
    cases = [
        ("5 4\n0 1\n1 2\n2 3\n3 4\n", 2),          # 0-based path
        ("5 4\n1 2\n2 3\n3 4\n4 5\n", 2),          # 1-based path
        ('{"n": 4, "edges": [[0,1],[1,2],[2,0],[2,3]]}', 2),
        ('{"vertices": [1,2,3], "edges": [[1,2],[2,3],[1,3]]}', 2),
        ("p edge 3 3\ne 1 2\ne 2 3\ne 1 3\n", 2),  # DIMACS
        ("3\n0 1 0\n1 0 1\n0 1 0\n", 1),           # adjacency matrix
        ("0 1\n1 2\n2 0\n", 2),                    # bare edge list
        ("4\n0 1 7\n1 2 7\n2 3 7\n3 0 7\n", None),  # m + edges w/ weight col -> see below
        ("", 0),
        ("6 0\n", 0),
    ]
    for text, expected in cases:
        answer, covers = solver.solve_text(text)
        if expected is not None:
            assert len(covers[0]) == expected, (text, covers)
    # 1-based labels preserved
    _, covers = solver.solve_text("3 3\n1 2\n2 3\n1 3\n")
    assert all(1 <= v <= 3 for v in covers[0]) and len(covers[0]) == 2
    return len(cases) + 1


def entrypoint_determinism():
    here = os.path.dirname(os.path.abspath(__file__))
    rng = random.Random(7)
    n, edges = 60, [(i, j) for i in range(60) for j in range(i + 1, 60)
                    if rng.random() < 0.12]
    text = f"{n} {len(edges)}\n" + "".join(f"{u} {v}\n" for u, v in edges)
    outputs = []
    for _ in range(2):
        with tempfile.TemporaryDirectory() as td:
            inp, out = os.path.join(td, "in"), os.path.join(td, "out")
            os.makedirs(inp)
            with open(os.path.join(inp, "case1.in"), "w") as f:
                f.write(text)
            env = dict(os.environ, MAKEFUN_INPUT_DIR=inp, MAKEFUN_OUTPUT_DIR=out)
            r = subprocess.run([sys.executable, os.path.join(here, "main.py")],
                               env=env, capture_output=True, timeout=120)
            assert r.returncode == 0, r.stderr
            with open(os.path.join(out, "case1.out"), "rb") as f:
                outputs.append((r.stdout, f.read()))
    assert outputs[0] == outputs[1], "non-deterministic output"
    cover = [int(x) for x in outputs[0][1].split()[1:]]
    s = set(cover)
    assert all(u in s or v in s for u, v in edges)
    return len(cover)


def timing():
    rng = random.Random(99)
    results = []
    for n, p in [(100, 0.05), (150, 0.04), (200, 0.015), (300, 0.01),
                 (120, 0.1), (80, 0.2), (200, 0.5)]:
        edges = [(i, j) for i in range(n) for j in range(i + 1, n)
                 if rng.random() < p]
        t0 = time.perf_counter()
        cover = solver.minimum_vertex_cover(n, edges)
        dt = time.perf_counter() - t0
        s = set(cover)
        assert all(u in s or v in s for u, v in edges)
        results.append((n, p, len(edges), len(cover), round(dt, 3)))
        print(f"  timing n={n} p={p} m={len(edges)} cover={len(cover)} {dt:.3f}s")
    # large bipartite + large path/cycle (polynomial paths)
    for label, n, edges in [
        ("bipartite300", 300, [(i, 150 + j) for i in range(150)
                               for j in range(150) if rng.random() < 0.05]),
        ("path5000", 5000, [(i, i + 1) for i in range(4999)]),
        ("cycle5000", 5000, [(i, (i + 1) % 5000) for i in range(5000)]),
    ]:
        t0 = time.perf_counter()
        cover = solver.minimum_vertex_cover(n, edges)
        dt = time.perf_counter() - t0
        s = set(cover)
        assert all(u in s or v in s for u, v in edges)
        results.append((label, n, len(edges), len(cover), round(dt, 3)))
        print(f"  timing {label} n={n} m={len(edges)} cover={len(cover)} {dt:.3f}s")
    return results


if __name__ == "__main__":
    total = 0
    total += structured(); print("structured ok")
    total += random_small(); print("random small ok")
    total += formats(); print("formats ok")
    print("entrypoint determinism ok, cover size", entrypoint_determinism())
    timing()
    print(f"ALL TESTS PASSED ({total} brute-force-checked graphs)")
