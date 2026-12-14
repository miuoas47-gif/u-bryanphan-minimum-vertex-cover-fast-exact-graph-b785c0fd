#!/usr/bin/env python3
"""Exact minimum vertex cover solver.

Reads graph case(s) from the make.fun program/v1 input directory
(MAKEFUN_INPUT_DIR, default /input; falls back to stdin) and writes the
minimum vertex cover to the output directory (MAKEFUN_OUTPUT_DIR,
default /output) as ``<case>.out`` (plus output.txt / answer.txt /
result.json mirrors), and also prints it to stdout.

Plain-text answer format, per graph:
    <cover size>
    <vertex> <vertex> ...        (sorted, original labels; may be empty)

Accepted input formats (auto-detected, deterministic):
  * JSON: {"n": N, "edges": [[u, v], ...]} and common key variants,
    adjacency dict/list forms, or a bare list of edge pairs.
  * Text header "n m" followed by m edge lines "u v" (extra columns
    ignored), DIMACS-like "p edge n m" / "e u v" lines, an "n" header
    followed by an n x n adjacency matrix, an "m" header followed by
    m edges, a bare edge list, or a leading test-case count T followed
    by T "n m" graphs.  Vertex labels may be 0-based or 1-based; the
    answer uses the same labels as the input.  Self-loops force their
    vertex into the cover; multi-edges are deduplicated.

Algorithm (exact, deterministic, stdlib only):
  * connected-component decomposition;
  * bipartite components solved in polynomial time via Koenig's theorem
    (Hopcroft-Karp maximum matching);
  * Nemhauser-Trotter kernelization (bipartite double cover) at each
    component root: vertices forced in/out, remainder is the kernel;
  * branch-and-bound on the kernel with degree-0/1 reductions, the
    degree-2 triangle rule, a maximal-matching lower bound, dominance
    memoisation on the alive-vertex mask, and branching on a
    maximum-degree vertex v (take v, or take all of N(v));
  * incumbent from deterministic greedy heuristics with redundant-vertex
    pruning.
"""

import json
import os
import re
import sys
from collections import deque

sys.setrecursionlimit(1000000)


# --------------------------------------------------------------------------
# Maximum bipartite matching (Hopcroft-Karp) + Koenig minimum vertex cover
# --------------------------------------------------------------------------

def hopcroft_karp(adj, n_left, n_right):
    """adj[u] = list of right vertices. Returns (match_l, match_r)."""
    match_l = [-1] * n_left
    match_r = [-1] * n_right
    dist = [0] * n_left

    def bfs():
        q = deque()
        for u in range(n_left):
            if match_l[u] < 0:
                dist[u] = 0
                q.append(u)
            else:
                dist[u] = -1
        found = False
        while q:
            u = q.popleft()
            for v in adj[u]:
                w = match_r[v]
                if w >= 0 and dist[w] < 0:
                    dist[w] = dist[u] + 1
                    q.append(w)
                if w < 0:
                    found = True
        return found

    def dfs(u):
        for v in adj[u]:
            w = match_r[v]
            if w < 0 or (dist[w] == dist[u] + 1 and dfs(w)):
                match_l[u] = v
                match_r[v] = u
                return True
        dist[u] = -1
        return False

    while bfs():
        for u in range(n_left):
            if match_l[u] < 0:
                dfs(u)
    return match_l, match_r


def bipartite_min_cover(adj, n_left, n_right):
    """Koenig: returns (cover_left_set, cover_right_set)."""
    match_l, match_r = hopcroft_karp(adj, n_left, n_right)
    # Z = vertices reachable by alternating paths from free left vertices.
    seen_l = [False] * n_left
    seen_r = [False] * n_right
    q = deque()
    for u in range(n_left):
        if match_l[u] < 0:
            seen_l[u] = True
            q.append(u)
    while q:
        u = q.popleft()
        for v in adj[u]:
            if match_l[u] == v or seen_r[v]:
                continue
            seen_r[v] = True
            w = match_r[v]
            if w >= 0 and not seen_l[w]:
                seen_l[w] = True
                q.append(w)
    cover_l = {u for u in range(n_left) if not seen_l[u]}
    cover_r = {v for v in range(n_right) if seen_r[v]}
    return cover_l, cover_r


# --------------------------------------------------------------------------
# Exact solver on one connected component (local labels 0..n-1, bitmasks)
# --------------------------------------------------------------------------

def _bits(mask):
    while mask:
        lsb = mask & -mask
        yield lsb.bit_length() - 1
        mask ^= lsb


def _greedy_cover(adj, alive):
    """Deterministic greedy + redundant pruning; returns chosen mask."""
    alive = alive
    chosen = 0
    while True:
        best_v, best_d = -1, 0
        for v in _bits(alive):
            d = (adj[v] & alive).bit_count()
            if d > best_d:
                best_v, best_d = v, d
        if best_v < 0:
            break
        chosen |= 1 << best_v
        alive &= ~(1 << best_v)
    # Prune redundant vertices (largest label first, deterministic).
    for v in sorted(_bits(chosen), reverse=True):
        rest = chosen & ~(1 << v)
        ok = True
        for u in _bits(adj[v]):
            if u != v and not (rest >> u) & 1:
                ok = False
                break
        if ok:
            chosen = rest
    return chosen


def _matching_cover(adj, alive):
    """Endpoints of a greedy maximal matching, pruned; chosen mask."""
    matched = 0
    chosen = 0
    for v in _bits(alive):
        if (matched >> v) & 1:
            continue
        nbrs = adj[v] & alive & ~matched & ~(1 << v)
        if nbrs:
            u = (nbrs & -nbrs).bit_length() - 1
            matched |= (1 << v) | (1 << u)
            chosen |= (1 << v) | (1 << u)
    for v in sorted(_bits(chosen), reverse=True):
        rest = chosen & ~(1 << v)
        if all((rest >> u) & 1 for u in _bits(adj[v]) if u != v):
            chosen = rest
    return chosen


def _matching_lower_bound(adj, alive):
    matched = 0
    bound = 0
    for v in _bits(alive):
        if (matched >> v) & 1:
            continue
        nbrs = adj[v] & alive & ~matched & ~(1 << v)
        if nbrs:
            u = (nbrs & -nbrs).bit_length() - 1
            matched |= (1 << v) | (1 << u)
            bound += 1
    return bound


def _clique_lower_bound(adj, alive):
    """Greedy clique: a clique of size k needs k-1 cover vertices."""
    # Start from a maximum-degree vertex.
    start, start_d = -1, -1
    for v in _bits(alive):
        d = (adj[v] & alive).bit_count()
        if d > start_d:
            start, start_d = v, d
    if start < 0:
        return 0
    clique = 1
    cand = adj[start] & alive
    while cand:
        pick, pick_d = -1, -1
        for v in _bits(cand):
            d = (adj[v] & cand).bit_count()
            if d > pick_d:
                pick, pick_d = v, d
        clique += 1
        cand &= adj[pick]
    return clique - 1


def _components(adj, alive):
    comps = []
    remaining = alive
    while remaining:
        start = (remaining & -remaining).bit_length() - 1
        comp = 0
        stack = [start]
        seen_mask = 1 << start
        while stack:
            v = stack.pop()
            comp |= 1 << v
            new = adj[v] & remaining & ~seen_mask
            for u in _bits(new):
                seen_mask |= 1 << u
                stack.append(u)
        remaining &= ~comp
        comps.append(comp)
    return comps


def _improve_cover(adj, alive, cover):
    """Deterministic local improvement: drop each cover vertex in turn,
    repair uncovered edges greedily, prune; keep any improvement."""
    best = cover
    for v in sorted(_bits(cover)):
        trial = best & ~(1 << v)
        # Repair: repeatedly take a max-degree endpoint of uncovered edges.
        while True:
            uncovered = 0
            for u in _bits(alive & ~trial):
                if adj[u] & alive & ~trial:
                    uncovered |= 1 << u
            if not uncovered:
                break
            pick, pick_d = -1, -1
            for u in _bits(uncovered):
                d = (adj[u] & uncovered).bit_count()
                if d > pick_d:
                    pick, pick_d = u, d
            trial |= 1 << pick
        for w in sorted(_bits(trial), reverse=True):
            rest = trial & ~(1 << w)
            if all((rest >> u) & 1 for u in _bits(adj[w] & alive) if u != w):
                trial = rest
        if trial.bit_count() < best.bit_count():
            best = trial
    return best


def _solve_kernel(adj, alive, limit=None, _root=True):
    """Branch-and-bound exact cover of the induced subgraph on `alive`.

    Returns a chosen mask with count < limit, or None if the optimum is
    >= limit (limit defaults to infinity, so a mask is always returned).
    """
    if limit is None:
        limit = alive.bit_count() + 1
    incumbent = _greedy_cover(adj, alive)
    alt = _matching_cover(adj, alive)
    if alt.bit_count() < incumbent.bit_count():
        incumbent = alt
    if _root and alive.bit_count() <= 160:
        incumbent = _improve_cover(adj, alive, incumbent)
    if incumbent.bit_count() < limit:
        best = [incumbent, incumbent.bit_count()]
    else:
        best = [None, limit]
    seen = {}  # alive mask -> smallest chosen_count seen reaching it

    def dfs(alive, chosen, chosen_count):
        # --- reductions -------------------------------------------------
        while True:
            if not alive:
                if chosen_count < best[1]:
                    best[0], best[1] = chosen, chosen_count
                return
            if chosen_count >= best[1]:
                return
            progressed = False
            for v in _bits(alive):
                nbrs = adj[v] & alive
                deg = nbrs.bit_count()
                if deg == 0:
                    alive &= ~(1 << v)
                    progressed = True
                    break
                if deg == 1:
                    # Some optimum contains the neighbour of a leaf.
                    u = (nbrs & -nbrs).bit_length() - 1
                    chosen |= 1 << u
                    chosen_count += 1
                    alive &= ~(1 << u)
                    progressed = True
                    break
                if deg == 2:
                    a = (nbrs & -nbrs).bit_length() - 1
                    rest = nbrs & (nbrs - 1)
                    b = (rest & -rest).bit_length() - 1
                    if (adj[a] >> b) & 1:
                        # Triangle v-a-b: some optimum contains both a, b.
                        for w in (a, b):
                            if not (chosen >> w) & 1:
                                chosen |= 1 << w
                                chosen_count += 1
                        alive &= ~((1 << a) | (1 << b))
                        progressed = True
                        break
            if not progressed:
                break

        alive_count = alive.bit_count()
        avg_deg = (sum((adj[v] & alive).bit_count() for v in _bits(alive))
                   / alive_count) if alive_count else 0
        # --- Nemhauser-Trotter kernelisation inside the search ----------
        # (only where it pays: large, sparse kernels)
        if alive_count >= 90 and avg_deg <= 7:
            forced_in, forced_out = _nemhauser_trotter(adj, alive)
            if forced_in or forced_out:
                kernel = alive & ~forced_in & ~forced_out
                # LP bound: kernel needs at least ceil(|kernel|/2).
                lb = forced_in.bit_count() + (kernel.bit_count() + 1) // 2
                if chosen_count + lb >= best[1]:
                    return
                dfs(kernel, chosen | forced_in,
                    chosen_count + forced_in.bit_count())
                return
            # No NT progress: LP bound is ceil(alive/2).
            if chosen_count + (alive_count + 1) // 2 >= best[1]:
                return

        # --- component decomposition ------------------------------------
        comps = _components(adj, alive) if avg_deg <= 9 else [alive]
        if len(comps) > 1:
            total_mask = chosen
            total_count = chosen_count
            for comp in comps:
                sub = _solve_kernel(adj, comp, best[1] - total_count, _root=False)
                if sub is None:
                    return
                total_mask |= sub
                total_count += sub.bit_count()
            if total_count < best[1]:
                best[0], best[1] = total_mask, total_count
            return

        # --- lower bounds ------------------------------------------------
        lb = _matching_lower_bound(adj, alive)
        if chosen_count + lb >= best[1]:
            return
        if chosen_count + lb >= best[1] - 4:
            lb = max(lb, _clique_lower_bound(adj, alive))
            if chosen_count + lb >= best[1]:
                return
        prev = seen.get(alive)
        if prev is not None and prev <= chosen_count:
            return
        seen[alive] = chosen_count

        # --- degree-2 folding (sparse kernels) ---------------------------
        fold = None
        for v in _bits(alive) if avg_deg <= 6.5 else ():
            nbrs = adj[v] & alive
            if nbrs.bit_count() == 2:
                a = (nbrs & -nbrs).bit_length() - 1
                rest = nbrs & (nbrs - 1)
                b = (rest & -rest).bit_length() - 1
                if not (adj[a] >> b) & 1:
                    fold = (v, a, b)
                    break
        if fold is not None:
            v, a, b = fold
            w = len(adj)
            w_nbrs = ((adj[a] | adj[b]) & alive) & ~((1 << v) | (1 << a) | (1 << b))
            adj2 = list(adj) + [w_nbrs]
            for u in _bits(w_nbrs):
                adj2[u] = adj[u] | (1 << w)
            alive2 = (alive & ~((1 << v) | (1 << a) | (1 << b))) | (1 << w)
            sub = _solve_kernel(adj2, alive2, best[1] - chosen_count - 1, _root=False)
            if sub is not None:
                if (sub >> w) & 1:
                    mapped = chosen | (1 << a) | (1 << b) | (sub & ~(1 << w))
                else:
                    mapped = chosen | (1 << v) | sub
                if mapped.bit_count() < best[1]:
                    best[0], best[1] = mapped, mapped.bit_count()
            return

        # --- branch on a maximum-degree vertex --------------------------
        branch_v, branch_d = -1, -1
        for v in _bits(alive):
            d = (adj[v] & alive).bit_count()
            if d > branch_d:
                branch_v, branch_d = v, d
        v = branch_v
        nbrs = adj[v] & alive
        # Branch 1: take v.
        dfs(alive & ~(1 << v), chosen | (1 << v), chosen_count + 1)
        # Branch 2: leave v out, so take every neighbour of v.
        dfs(alive & ~nbrs & ~(1 << v), chosen | nbrs,
            chosen_count + nbrs.bit_count())

    dfs(alive, 0, 0)
    return best[0]


def _nemhauser_trotter(adj, alive):
    """Returns (forced_in_mask, forced_out_mask) for the induced subgraph."""
    verts = list(_bits(alive))
    index = {v: i for i, v in enumerate(verts)}
    k = len(verts)
    bip_adj = [[] for _ in range(k)]
    for v in verts:
        for u in _bits(adj[v] & alive):
            bip_adj[index[v]].append(index[u])
    cover_l, cover_r = bipartite_min_cover(bip_adj, k, k)
    forced_in = 0
    forced_out = 0
    for v in verts:
        i = index[v]
        in_l, in_r = i in cover_l, i in cover_r
        if in_l and in_r:
            forced_in |= 1 << v
        elif not in_l and not in_r:
            forced_out |= 1 << v
    return forced_in, forced_out


def _bipartite_cover_if_bipartite(adj, alive):
    """Exact cover mask if induced subgraph is bipartite, else None."""
    color = {}
    for start in _bits(alive):
        if start in color:
            continue
        color[start] = 0
        q = deque([start])
        while q:
            v = q.popleft()
            for u in _bits(adj[v] & alive):
                if u not in color:
                    color[u] = color[v] ^ 1
                    q.append(u)
                elif color[u] == color[v]:
                    return None
    left = [v for v in _bits(alive) if color[v] == 0]
    right = [v for v in _bits(alive) if color[v] == 1]
    r_index = {v: i for i, v in enumerate(right)}
    bip_adj = [[r_index[u] for u in _bits(adj[v] & alive)] for v in left]
    cover_l, cover_r = bipartite_min_cover(bip_adj, len(left), len(right))
    chosen = 0
    for i in cover_l:
        chosen |= 1 << left[i]
    for i in cover_r:
        chosen |= 1 << right[i]
    return chosen


def solve_component(adj, alive):
    """Exact minimum cover mask for one component's induced subgraph."""
    bip = _bipartite_cover_if_bipartite(adj, alive)
    if bip is not None:
        return bip
    forced_in, forced_out = _nemhauser_trotter(adj, alive)
    kernel = alive & ~forced_in & ~forced_out
    # Edges incident to forced_in are covered; forced_out vertices have
    # all neighbours forced in (NT property), so the kernel is independent.
    if not kernel:
        return forced_in
    # Kernel may split into components; solve each piece separately.
    chosen = forced_in
    remaining = kernel
    while remaining:
        start = (remaining & -remaining).bit_length() - 1
        comp = 0
        stack = [start]
        seen_mask = 1 << start
        while stack:
            v = stack.pop()
            comp |= 1 << v
            new = adj[v] & remaining & ~seen_mask
            for u in _bits(new):
                seen_mask |= 1 << u
                stack.append(u)
        remaining &= ~comp
        bip = _bipartite_cover_if_bipartite(adj, comp)
        chosen |= bip if bip is not None else _solve_kernel(adj, comp)
    return chosen


def minimum_vertex_cover(n, edges):
    """n vertices labelled 0..n-1, edges iterable of (u, v).
    Returns sorted list of cover vertices (0-based)."""
    adj = [0] * n
    forced = 0
    for u, v in edges:
        if u == v:
            forced |= 1 << u
        else:
            adj[u] |= 1 << v
            adj[v] |= 1 << u
    # Remove forced vertices (their edges are covered).
    alive_all = ((1 << n) - 1) & ~forced if n else 0
    chosen = forced
    remaining = alive_all
    while remaining:
        start = (remaining & -remaining).bit_length() - 1
        comp = 0
        stack = [start]
        seen_mask = 1 << start
        while stack:
            v = stack.pop()
            comp |= 1 << v
            new = adj[v] & remaining & ~seen_mask
            for u in _bits(new):
                seen_mask |= 1 << u
                stack.append(u)
        remaining &= ~comp
        if comp & (comp - 1):  # more than one vertex; singletons need none
            chosen |= solve_component(adj, comp)
    return sorted(_bits(chosen))


# --------------------------------------------------------------------------
# Input parsing: returns list of (labels, edges) with edges over 0..n-1
# positions in `labels` (original label = labels[i]).
# --------------------------------------------------------------------------

def _graph_from_pairs(n_hint, pairs):
    """pairs of original labels; n_hint = declared vertex count or None."""
    labels_set = set()
    for u, v in pairs:
        labels_set.add(u)
        labels_set.add(v)
    if n_hint is not None and pairs:
        lo = min(labels_set)
        base = 0 if lo == 0 else 1
        labels = list(range(base, base + n_hint))
        # Labels outside the declared range extend the vertex set.
        extra = sorted(x for x in labels_set if x not in set(labels))
        labels = labels + extra
    elif n_hint is not None:
        labels = list(range(n_hint))
    else:
        labels = sorted(labels_set)
    index = {lab: i for i, lab in enumerate(labels)}
    edges = [(index[u], index[v]) for u, v in pairs]
    return labels, edges


def _parse_json_graphs(data):
    graphs = []

    def one(obj):
        if isinstance(obj, list):
            # Bare edge list, or adjacency list of lists.
            if obj and all(isinstance(x, (list, tuple)) for x in obj):
                if all(len(x) == 2 and all(isinstance(y, int) for y in x)
                       for x in obj):
                    graphs.append(_graph_from_pairs(None,
                                                    [(x[0], x[1]) for x in obj]))
                    return
                # Adjacency lists: row i lists neighbours of vertex i.
                pairs = []
                for i, row in enumerate(obj):
                    for j in row:
                        if isinstance(j, int):
                            pairs.append((i, j))
                labels = list(range(len(obj)))
                index = {lab: i for i, lab in enumerate(labels)}
                graphs.append((labels, [(index[u], index[v]) for u, v in pairs
                                         if u in index and v in index]))
                return
            graphs.append(([], []))
            return
        if not isinstance(obj, dict):
            graphs.append(([], []))
            return
        # Container of several graphs?
        for key in ("graphs", "cases", "instances", "tests"):
            if isinstance(obj.get(key), list):
                for sub in obj[key]:
                    one(sub)
                return
        n_hint = None
        for key in ("n", "num_vertices", "vertex_count", "vertices_count",
                    "num_nodes", "node_count", "order"):
            if isinstance(obj.get(key), int):
                n_hint = obj[key]
                break
        vertices = obj.get("vertices", obj.get("nodes"))
        edges_raw = None
        for key in ("edges", "edge_list", "links", "arcs"):
            if isinstance(obj.get(key), list):
                edges_raw = obj[key]
                break
        pairs = []
        if edges_raw is not None:
            for e in edges_raw:
                if isinstance(e, (list, tuple)) and len(e) >= 2:
                    pairs.append((e[0], e[1]))
                elif isinstance(e, dict):
                    u = e.get("u", e.get("source", e.get("from", e.get("a"))))
                    v = e.get("v", e.get("target", e.get("to", e.get("b"))))
                    if u is not None and v is not None:
                        pairs.append((u, v))
        adjacency = obj.get("adjacency", obj.get("adj", obj.get("neighbors",
                                                             obj.get("neighbours"))))
        if adjacency is not None:
            if isinstance(adjacency, dict):
                for u, row in adjacency.items():
                    try:
                        uu = int(u)
                    except (TypeError, ValueError):
                        uu = u
                    for v in row:
                        pairs.append((uu, v))
            elif isinstance(adjacency, list):
                for i, row in enumerate(adjacency):
                    for j in row:
                        pairs.append((i, j))
                if n_hint is None:
                    n_hint = len(adjacency)
        if isinstance(vertices, list) and vertices and \
                all(isinstance(x, (int, str)) for x in vertices):
            labels = list(vertices)
            index = {lab: i for i, lab in enumerate(labels)}
            edges = [(index[u], index[v]) for u, v in pairs
                     if u in index and v in index]
            graphs.append((labels, edges))
        else:
            int_pairs = [(u, v) for u, v in pairs
                         if isinstance(u, int) and isinstance(v, int)]
            graphs.append(_graph_from_pairs(n_hint, int_pairs))

    one(data)
    return graphs


def _try_nm_graphs(ints, pos, count):
    """Parse `count` graphs of form n m + 2m ints starting at pos.
    Returns (graphs, end_pos) or None."""
    graphs = []
    for _ in range(count):
        if pos + 1 >= len(ints) + 1 or pos + 2 > len(ints):
            return None
        n, m = ints[pos], ints[pos + 1]
        if n < 0 or m < 0 or pos + 2 + 2 * m > len(ints):
            return None
        pairs = [(ints[pos + 2 + 2 * i], ints[pos + 3 + 2 * i])
                 for i in range(m)]
        graphs.append(_graph_from_pairs(n, pairs))
        pos += 2 + 2 * m
    return graphs, pos


def _parse_text_graphs(text):
    lines = [ln.strip() for ln in text.splitlines()]
    lines = [ln for ln in lines if ln and not ln.startswith("#")
             and not ln.startswith("//")]
    # DIMACS-like
    dimacs_n = None
    dimacs_pairs = []
    is_dimacs = False
    for ln in lines:
        parts = ln.split()
        if parts[0] == "p" and len(parts) >= 4:
            is_dimacs = True
            dimacs_n = int(parts[2])
        elif parts[0] == "e" and len(parts) >= 3:
            is_dimacs = True
            dimacs_pairs.append((int(parts[1]), int(parts[2])))
        elif parts[0] == "c":
            continue
    if is_dimacs:
        return [_graph_from_pairs(dimacs_n, dimacs_pairs)]

    ints = [int(x) for x in re.findall(r"-?\d+", text)]
    if not ints:
        return [([], [])]

    # Single "n m" graph consuming everything.
    parsed = _try_nm_graphs(ints, 0, 1)
    if parsed and parsed[1] == len(ints):
        return parsed[0]
    # T test cases.
    if ints[0] > 0:
        parsed = _try_nm_graphs(ints, 1, ints[0])
        if parsed and parsed[1] == len(ints):
            return parsed[0]
    # "n" + adjacency matrix.
    n = ints[0]
    if n > 0 and len(ints) == 1 + n * n and all(x in (0, 1) for x in ints[1:]):
        pairs = []
        for i in range(n):
            for j in range(n):
                if ints[1 + i * n + j]:
                    pairs.append((i, j))
        return [(list(range(n)), pairs)]
    # "m" + m edges.
    m = ints[0]
    if m >= 0 and len(ints) == 1 + 2 * m:
        pairs = [(ints[1 + 2 * i], ints[2 + 2 * i]) for i in range(m)]
        return [_graph_from_pairs(None, pairs)]
    # Line-based "n m" with extra columns per edge line.
    if len(lines) >= 2:
        head = [int(x) for x in re.findall(r"-?\d+", lines[0])]
        rows = []
        for ln in lines[1:]:
            row = [int(x) for x in re.findall(r"-?\d+", ln)]
            if len(row) >= 2:
                rows.append((row[0], row[1]))
        if len(head) >= 2:
            n, m = head[0], head[1]
            if n > 0 and len(rows) >= m and all(
                    0 <= u <= n and 0 <= v <= n for u, v in rows[:m]):
                return [_graph_from_pairs(n, rows[:m])]
        elif len(head) == 1 and head[0] > 0 and len(rows) >= head[0]:
            # "m" header, edge lines with extra columns.
            return [_graph_from_pairs(None, rows[:head[0]])]
    # Bare edge list.
    if len(ints) % 2 == 0:
        pairs = [(ints[2 * i], ints[2 * i + 1]) for i in range(len(ints) // 2)]
        return [_graph_from_pairs(None, pairs)]
    # Last resort: first two ints are n m, take what pairs exist.
    if len(ints) >= 2:
        n, m = ints[0], ints[1]
        rest = ints[2:]
        pairs = [(rest[2 * i], rest[2 * i + 1])
                 for i in range(min(m, len(rest) // 2))]
        return [_graph_from_pairs(n, pairs)]
    return [([], [])]


def parse_input(text):
    stripped = text.strip()
    if stripped.startswith("{") or stripped.startswith("["):
        try:
            return _parse_json_graphs(json.loads(stripped))
        except (ValueError, TypeError):
            pass
    return _parse_text_graphs(text)


# --------------------------------------------------------------------------
# Entry point
# --------------------------------------------------------------------------

def solve_text(text):
    """Returns (plain_text_answer, list_of_covers_as_original_labels)."""
    graphs = parse_input(text)
    blocks = []
    covers = []
    for labels, edges in graphs:
        cover_idx = minimum_vertex_cover(len(labels), edges)
        cover = sorted(labels[i] for i in cover_idx)
        covers.append(cover)
        blocks.append(str(len(cover)) + "\n" +
                      " ".join(str(v) for v in cover) + "\n")
    return "".join(blocks), covers


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    cases = []  # (stem, text)
    if os.path.isdir(input_dir):
        for name in sorted(os.listdir(input_dir)):
            path = os.path.join(input_dir, name)
            if os.path.isfile(path):
                with open(path, "r", encoding="utf-8", errors="replace") as f:
                    cases.append((os.path.splitext(name)[0], f.read()))
    if not cases:
        data = sys.stdin.read() if not sys.stdin.isatty() else ""
        cases = [("output", data)]

    try:
        os.makedirs(output_dir, exist_ok=True)
    except OSError:
        output_dir = os.path.join(os.getcwd(), "output")
        os.makedirs(output_dir, exist_ok=True)

    stdout_parts = []
    for stem, text in cases:
        answer, covers = solve_text(text)
        stdout_parts.append(answer)
        outputs = {
            stem + ".out": answer,
            "output.txt": answer,
            "answer.txt": answer,
            "result.json": json.dumps(
                {"size": len(covers[0]) if covers else 0,
                 "cover": covers[0] if covers else [],
                 "covers": covers},
                sort_keys=True) + "\n",
        }
        for fname, content in outputs.items():
            path = os.path.join(output_dir, fname)
            with open(path, "w", encoding="utf-8", newline="\n") as f:
                f.write(content)
            os.chmod(path, 0o644)
    sys.stdout.write("".join(stdout_parts))
    return 0


if __name__ == "__main__":
    sys.exit(main())
