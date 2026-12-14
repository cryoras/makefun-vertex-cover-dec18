# Minimum Vertex Cover: exact solver, Python standard library only.
# Reads the single batch file in $MAKEFUN_INPUT_DIR (default /input),
# writes one exact optimum per graph to the matching .out file in
# $MAKEFUN_OUTPUT_DIR (default /output).
#
# Method, per connected component:
#   * bipartite component -> Koenig: optimum = maximum matching
#     (Hopcroft-Karp);
#   * sparse component -> branch-and-bound on the cover side with
#     kernelization reductions (isolated vertex, degree-1 leaf,
#     degree-2 triangle), a maximal-matching lower bound, memoised
#     states, and branching "take v" vs "take all neighbours of v"
#     on a maximum-degree vertex v;
#   * denser component -> complement symmetry (cover = n - maximum
#     independent set = n - maximum clique of the complement) solved
#     by a bitset MaxClique branch-and-bound (BBMC colour-sort bound,
#     vertices relabelled by descending complement degree).
# Adjacency is stored as Python int bitmasks throughout.
import os
import sys

sys.setrecursionlimit(10000)


def greedy_cover_ub(n, adj):
    """Greedy maximum-degree cover, pruned of redundant vertices,
    plus a few deterministic randomised restarts. Upper bound."""
    full = (1 << n) - 1
    best = n
    state = 0x9E3779B9
    for trial in range(2):
        mask = full
        cover = 0
        while True:
            m = mask
            bv = -1
            bd = 0
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                d = (adj[v] & mask).bit_count()
                if trial:
                    state = (state * 1664525 + 1013904223) & 0xFFFFFFFF
                    d = d * 16 + (state >> 28)
                if d > bd:
                    bd = d
                    bv = v
            if bv < 0 or (trial == 0 and bd == 0):
                break
            if trial and bd < 16:  # every remaining vertex isolated
                break
            cover |= 1 << bv
            mask &= ~(1 << bv)
        c = cover
        while c:
            lsb = c & -c
            v = lsb.bit_length() - 1
            c ^= lsb
            if adj[v] & ~(cover & ~lsb) == 0:
                cover &= ~lsb
        size = cover.bit_count()
        if size < best:
            best = size
            if best == 0:
                break
    return best


def mvc_branch_bound(n, adj):
    """Exact minimum vertex cover by branch-and-bound (sparse graphs)."""
    best = [greedy_cover_ub(n, adj)]
    memo = {}

    def dfs(mask, cost):
        # Kernelization reductions, applied to a fixed point.
        while True:
            m = mask
            deg1 = -1
            deg2 = -1
            maxv = -1
            maxd = 0
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                d = (adj[v] & mask).bit_count()
                if d == 0:
                    mask &= ~lsb
                elif d == 1:
                    deg1 = v
                elif d == 2:
                    deg2 = v
                if d > maxd:
                    maxd = d
                    maxv = v
            if not mask:
                if cost < best[0]:
                    best[0] = cost
                return
            if deg1 >= 0:
                # Leaf: some optimum takes its only neighbour.
                nb = adj[deg1] & mask
                u = (nb & -nb).bit_length() - 1
                cost += 1
                mask &= ~(1 << u)
                mask &= ~(1 << deg1)
                if cost >= best[0]:
                    return
                continue
            if deg2 >= 0:
                nb = adj[deg2] & mask
                a = (nb & -nb).bit_length() - 1
                b = (nb & (nb - 1)).bit_length() - 1
                if adj[a] >> b & 1:
                    # Triangle v-a-b: some optimum takes a and b.
                    cost += 2
                    mask &= ~(1 << deg2)
                    mask &= ~(1 << a)
                    mask &= ~(1 << b)
                    if cost >= best[0]:
                        return
                    continue
            break
        # Lower bound: size of a greedy maximal matching.
        cnt = 0
        m = mask
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            nb = adj[v] & m
            if nb:
                u = (nb & -nb).bit_length() - 1
                cnt += 1
                m &= ~(1 << v)
                m &= ~(1 << u)
            else:
                m &= ~lsb
        if cost + cnt >= best[0]:
            return
        if memo.get(mask, 1 << 30) <= cost:
            return
        memo[mask] = cost
        v = maxv
        nb = adj[v] & mask
        dfs(mask & ~(1 << v), cost + 1)                      # take v
        dfs(mask & ~nb & ~(1 << v), cost + nb.bit_count())   # take N(v)

    dfs((1 << n) - 1, 0)
    return best[0]


def greedy_clique_lb(n, cadj):
    """Greedy clique in the complement graph. Lower bound on alpha."""
    full = (1 << n) - 1
    order = sorted(range(n), key=lambda v: -cadj[v].bit_count())
    best = 0
    for start in [None] + order[:4]:
        cand = full if start is None else cadj[start] | (1 << start)
        size = 0
        while cand:
            m = cand
            bv = -1
            bd = -1
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                d = (cadj[v] & cand).bit_count()
                if d > bd:
                    bd = d
                    bv = v
            size += 1
            cand &= cadj[bv]
        if size > best:
            best = size
    return best


def mvc_max_clique(n, adj):
    """Exact cover via maximum clique of the complement (denser graphs).
    Bitset branch-and-bound with greedy colour-sort bound (BBMC)."""
    full = (1 << n) - 1
    cadj0 = [full & ~adj[v] & ~(1 << v) for v in range(n)]
    # Relabel by descending complement degree (ascending degree in G):
    # colour classes are filled from low-index vertices first, and this
    # ordering makes the colour bound much tighter in practice.
    cdeg = [cadj0[v].bit_count() for v in range(n)]
    if max(cdeg) - min(cdeg) <= 2:
        # Near-regular: degree order carries no signal, so use a
        # degeneracy ordering of the complement instead.
        remaining = full
        deg = cdeg[:]
        perm = []
        for _ in range(n):
            v = min((deg[u], u) for u in range(n) if remaining >> u & 1)[1]
            perm.append(v)
            remaining &= ~(1 << v)
            nb = cadj0[v] & remaining
            while nb:
                lsb = nb & -nb
                deg[lsb.bit_length() - 1] -= 1
                nb ^= lsb
    else:
        perm = sorted(range(n), key=lambda v: -cdeg[v])
    pos = [0] * n
    for i, v in enumerate(perm):
        pos[v] = i
    cadj = [0] * n
    for i, v in enumerate(perm):
        nb = cadj0[v]
        mm = 0
        while nb:
            lsb = nb & -nb
            mm |= 1 << pos[lsb.bit_length() - 1]
            nb ^= lsb
        cadj[i] = mm
    best = [greedy_clique_lb(n, cadj)]
    orders = [[0] * n for _ in range(n + 1)]
    colors = [[0] * n for _ in range(n + 1)]

    def color_sort(P, depth):
        order = orders[depth]
        col = colors[depth]
        i = 0
        k = 1
        Q = P
        while P:
            while Q:
                lsb = Q & -Q
                v = lsb.bit_length() - 1
                P &= ~lsb
                Q &= ~lsb
                Q &= ~cadj[v]
                order[i] = v
                col[i] = k
                i += 1
            k += 1
            Q = P
        return i

    def expand(P, depth, size):
        order = orders[depth]
        col = colors[depth]
        for i in range(size - 1, -1, -1):
            if depth + col[i] <= best[0]:
                return
            v = order[i]
            new_p = P & cadj[v]
            if new_p:
                expand(new_p, depth + 1, color_sort(new_p, depth + 1))
            elif depth + 1 > best[0]:
                best[0] = depth + 1
            P &= ~(1 << v)

    expand(full, 0, color_sort(full, 0))
    return n - best[0]


def bipartite_mvc(n, adj):
    """Maximum matching size if the component is bipartite, else None.
    By Koenig's theorem that size is the minimum vertex cover."""
    color = [-1] * n
    for s in range(n):
        if color[s] >= 0:
            continue
        color[s] = 0
        stack = [s]
        while stack:
            v = stack.pop()
            nb = adj[v]
            while nb:
                lsb = nb & -nb
                u = lsb.bit_length() - 1
                nb ^= lsb
                if color[u] < 0:
                    color[u] = color[v] ^ 1
                    stack.append(u)
                elif color[u] == color[v]:
                    return None
    # Hopcroft-Karp from the colour-0 side.
    left = [v for v in range(n) if color[v] == 0]
    adj_l = {}
    for v in left:
        lst = []
        nb = adj[v]
        while nb:
            lsb = nb & -nb
            lst.append(lsb.bit_length() - 1)
            nb ^= lsb
        adj_l[v] = lst
    pair_u = {v: -1 for v in left}
    pair_v = [-1] * n
    dist = {}

    def bfs():
        queue = []
        for v in left:
            if pair_u[v] < 0:
                dist[v] = 0
                queue.append(v)
            else:
                dist[v] = -1
        found = False
        for v in queue:
            for u in adj_l[v]:
                w = pair_v[u]
                if w < 0:
                    found = True
                elif dist[w] < 0:
                    dist[w] = dist[v] + 1
                    queue.append(w)
        return found

    def dfs(v):
        for u in adj_l[v]:
            w = pair_v[u]
            if w < 0 or (dist[w] == dist[v] + 1 and dfs(w)):
                pair_u[v] = u
                pair_v[u] = v
                return True
        dist[v] = -1
        return False

    matching = 0
    while bfs():
        for v in left:
            if pair_u[v] < 0 and dfs(v):
                matching += 1
    return matching


def solve_component(n, adj):
    bip = bipartite_mvc(n, adj)
    if bip is not None:
        return bip
    avg_deg = sum(a.bit_count() for a in adj) / n
    if avg_deg <= 3.5:
        return mvc_branch_bound(n, adj)
    return mvc_max_clique(n, adj)


def solve_graph(n, adj):
    total = 0
    seen = 0
    for s in range(n):
        if seen >> s & 1 or adj[s] == 0:
            continue
        stack = [s]
        seen |= 1 << s
        verts = []
        while stack:
            v = stack.pop()
            verts.append(v)
            nb = adj[v] & ~seen
            while nb:
                lsb = nb & -nb
                seen |= lsb
                stack.append(lsb.bit_length() - 1)
                nb ^= lsb
        if len(verts) == n:
            total += solve_component(n, adj)
        else:
            idx = {v: i for i, v in enumerate(verts)}
            ladj = [0] * len(verts)
            for v in verts:
                nb = adj[v]
                mm = 0
                while nb:
                    lsb = nb & -nb
                    mm |= 1 << idx[lsb.bit_length() - 1]
                    nb ^= lsb
                ladj[idx[v]] = mm
            total += solve_component(len(verts), ladj)
    return total


def main():
    inp = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = [f for f in os.listdir(inp) if f.endswith(".in")]
    if not names:
        names = os.listdir(inp)
    name = names[0]
    with open(os.path.join(inp, name), "rb") as fh:
        data = list(map(int, fh.read().split()))
    answers = []
    i = 1
    for _ in range(data[0]):
        n, m = data[i], data[i + 1]
        i += 2
        adj = [0] * n
        for _ in range(m):
            u, v = data[i], data[i + 1]
            i += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        answers.append(str(solve_graph(n, adj)))
    os.makedirs(out, exist_ok=True)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out, out_name), "w") as fh:
        fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
