# u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/miuoas47-gif/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/miuoas47-gif/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

A fast **exact** minimum vertex cover solver in pure Python (stdlib only,
deterministic, byte-identical reruns), built for make.fun's
"Minimum Vertex Cover: Fast Exact Graph Kernel" bounty.
Referral: https://make.fun/r/6gvkzysc

## Approach

- Connected-component decomposition; each component solved independently.
- Bipartite components are solved in polynomial time via König's theorem
  (Hopcroft–Karp maximum matching), so paths, cycles, trees, grids and
  bipartite graphs of any size are instant.
- Nemhauser–Trotter kernelization (minimum cover of the bipartite double
  cover) fixes vertices that are in/out of some optimum and shrinks the
  rest to a kernel before branching.
- Branch-and-bound on the kernel with bitmask adjacency: degree-0/1
  reductions, the degree-2 triangle rule, a maximal-matching lower bound
  plus a greedy-clique lower bound, dominance memoisation on the
  alive-vertex mask, and branching on a maximum-degree vertex `v`
  (take `v`, or take all of `N(v)`).
- Incumbent from deterministic greedy heuristics with redundant-vertex
  pruning. Self-loops force their vertex in; multi-edges are deduplicated.

## Contract

Entrypoint `main.py` at the repository root, run with no arguments
(`python3 main.py`), exit code 0. It reads the case file(s) from
`MAKEFUN_INPUT_DIR` (default `/input`; falls back to stdin) and writes
`<case>.out` (plus `output.txt` / `answer.txt` / `result.json` mirrors)
to `MAKEFUN_OUTPUT_DIR` (default `/output`), also printing the answer to
stdout.

Accepted input formats (auto-detected): `n m` header followed by `m` edge
lines (0- or 1-based labels, extra columns ignored), DIMACS-like
`p edge n m` / `e u v`, `n` plus an adjacency matrix, `m` plus `m` edges,
a bare edge list, a leading test-case count, and JSON
(`{"n": N, "edges": [[u, v], ...]}` and common variants).

Output per graph: the cover size on the first line, then the sorted cover
vertices (original labels) space-separated on the second line.

## Run it

```sh
python3 main.py            # reads /input, writes /output
printf '5 4\n0 1\n1 2\n2 3\n3 4\n' | python3 main.py
python3 test_solver.py     # brute-force optimality + timing self-tests
```

## Test evidence

`test_solver.py` verifies optimality against brute force on 821 graphs:
structured cases (empty, complete, paths, cycles, complete bipartite,
disconnected, isolated vertices, self-loops, multi-edges, Petersen) plus
750 random small graphs (general and bipartite, some with self-loops).
It also checks 11 input-format cases, runs the entrypoint twice on an
n=60 instance and byte-compares stdout and the `.out` file, and times
larger instances. All tests pass; representative timings (local):
random n=100 p=0.05 in 0.04s, n=150 p=0.04 in 1.1s, n=200 p=0.015 in
0.04s, n=300 p=0.01 in 0.03s, n=80 p=0.2 in 0.7s, n=200 p=0.5 in 3.7s,
bipartite n=300 in 0.002s, path/cycle n=5000 in 0.03s.

---

<sub>Entered on [make.fun](https://make.fun/?ref=6gvkzysc&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
