"""Exact minimum vertex cover for batches of small graphs.

Reads the single batch file in /input and writes one answer per graph
to the matching file in /output.  A minimum vertex cover is the
complement of a maximum independent set, so both solvers below search
for a maximum independent set over vertex bitmasks:

* sparse graphs: branch-and-reduce.  Vertices of degree at most one
  are taken into the independent set, a degree-two vertex branches
  against taking both of its neighbours, a degree-three vertex
  branches against taking two of its neighbours (in some optimum
  either the vertex is taken or at least two neighbours are), and
  otherwise the search branches on a highest-degree vertex.
  Subproblems are memoised by their vertex mask.
* denser graphs: a Tomita-style maximum-clique branch and bound on
  the complement graph, with greedy colouring bounds, a greedy
  independent set as the starting bound, and vertices relabelled by
  degree when the degree spread makes that pay.
"""

import os

BIT = [1 << i for i in range(40)]


def alpha_sparse(adj, n):
    """Size of a maximum independent set, by branch-and-reduce."""
    # Negated closed neighbourhoods, so removing one from a mask is a
    # single AND with no inversion in the inner loop.
    closed = [~(adj[i] | BIT[i]) for i in range(n)]
    cache = {}

    def solve(mask, adj=adj, closed=closed, cache=cache):
        taken = 0
        while True:
            if not mask:
                return taken
            hit = cache.get(mask)
            if hit is not None:
                return taken + hit
            best_v = -1
            best_d = -1
            low = -1
            deg2 = -1
            deg3 = -1
            m = mask
            while m:
                lsb = m & -m
                m ^= lsb
                v = lsb.bit_length() - 1
                d = (adj[v] & mask).bit_count()
                if d <= 1:
                    low = v
                    break
                if d == 2:
                    if deg2 < 0:
                        deg2 = v
                elif d == 3:
                    if deg3 < 0:
                        deg3 = v
                if d > best_d:
                    best_d = d
                    best_v = v
            if low >= 0:
                # A vertex of degree at most one is in some optimum.
                taken += 1
                mask &= closed[low]
                continue
            if deg2 >= 0:
                v = deg2
                nb = adj[v] & mask
                u = (nb & -nb).bit_length() - 1
                w = (nb ^ BIT[u]).bit_length() - 1
                if adj[u] >> w & 1:
                    # Triangle: taking v loses nothing.
                    taken += 1
                    mask &= closed[v]
                    continue
                a = 1 + solve(mask & closed[v])
                b = 2 + solve(mask & closed[u] & closed[w])
                r = a if a >= b else b
            elif deg3 >= 0:
                v = deg3
                nb = adj[v] & mask
                u = (nb & -nb).bit_length() - 1
                nb ^= BIT[u]
                w = (nb & -nb).bit_length() - 1
                x = (nb ^ BIT[w]).bit_length() - 1
                r = 1 + solve(mask & closed[v])
                if not adj[u] >> w & 1:
                    cand = 2 + solve(mask & closed[u] & closed[w])
                    if cand > r:
                        r = cand
                if not adj[u] >> x & 1:
                    cand = 2 + solve(mask & closed[u] & closed[x])
                    if cand > r:
                        r = cand
                if not adj[w] >> x & 1:
                    cand = 2 + solve(mask & closed[w] & closed[x])
                    if cand > r:
                        r = cand
            else:
                v = best_v
                a = 1 + solve(mask & closed[v])
                b = solve(mask ^ BIT[v])
                r = a if a >= b else b
            cache[mask] = r
            return taken + r

    return solve((1 << n) - 1)


def alpha_dense(adj, n, degs, relabel):
    """Size of a maximum independent set, as a maximum clique of the
    complement graph, by branch and bound with colouring bounds."""
    if relabel:
        order = sorted(range(n), key=degs.__getitem__)
        pos = [0] * n
        for i, v in enumerate(order):
            pos[v] = i
        new = [0] * n
        for i, v in enumerate(order):
            nb = adj[v]
            s = 0
            while nb:
                lsb = nb & -nb
                nb ^= lsb
                s |= BIT[pos[lsb.bit_length() - 1]]
            new[i] = s
        adj = new
        degs = [degs[v] for v in order]

    full = (1 << n) - 1
    comp = [full ^ (adj[i] | BIT[i]) for i in range(n)]
    # Negated, as in alpha_sparse: one AND per colouring step.
    comp_closed = [~(comp[i] | BIT[i]) for i in range(n)]

    # Greedy independent set, lowest degree first, as the first bound.
    # After relabelling the degrees are already in ascending order,
    # so the greedy scan needs no sort in that case.
    blocked = 0
    best = [0]
    for v in (range(n) if relabel else sorted(range(n), key=degs.__getitem__)):
        if not blocked & BIT[v]:
            best[0] += 1
            blocked |= adj[v] | BIT[v]

    def expand(r, cand, comp=comp, comp_closed=comp_closed, best=best):
        # Greedy colouring of the complement graph: colour classes are
        # cliques of the original graph, so a vertex coloured k can
        # extend the current clique by at most k.  Vertex and colour
        # are packed into one int (colour in the high bits; vertices
        # are below 64), so the colouring builds a single list.
        verts = []
        va = verts.append
        p = cand
        k = 0
        while p:
            k += 64
            avail = p
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                va(k | v)
                p ^= lsb
                avail &= comp_closed[v]
        for vc in reversed(verts):
            if r + (vc >> 6) <= best[0]:
                return
            v = vc & 63
            new_cand = cand & comp[v]
            if new_cand:
                expand(r + 1, new_cand)
            elif r + 1 > best[0]:
                best[0] = r + 1
            cand ^= BIT[v]

    expand(0, full)
    return best[0]


def min_cover(adj, n):
    degs = [a.bit_count() for a in adj]
    avg = sum(degs) / n
    if avg < 4.5:
        return n - alpha_sparse(adj, n)
    # Relabelling by degree pays up to a higher average degree than
    # first tuned: on medium-density graphs (average degree 9 to 12)
    # it cuts the colouring search by far more than the rebuild
    # costs, while denser graphs are already proved quickly.
    relabel = avg <= 12.0 and max(degs) - min(degs) >= 3
    return n - alpha_dense(adj, n, degs, relabel)


def main():
    in_dir = "/input"
    out_dir = "/output"
    if not os.path.isdir(in_dir):
        in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "input")
        out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        nums = list(map(int, f.read().split()))

    answers = []
    i = 1
    bit = BIT
    for _ in range(nums[0]):
        n = nums[i]
        m = nums[i + 1]
        i += 2
        adj = [0] * n
        end = i + 2 * m
        for u, v in zip(nums[i:end:2], nums[i + 1:end:2]):
            adj[u] |= bit[v]
            adj[v] |= bit[u]
        i = end
        answers.append(str(min_cover(adj, n)))

    stem = name[:-3] if name.endswith(".in") else name.rsplit(".", 1)[0]
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, stem + ".out"), "w") as f:
        f.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
