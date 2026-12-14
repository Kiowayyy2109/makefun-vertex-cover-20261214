import os
import sys

# Exact minimum vertex cover for batches of graphs on at most 40
# vertices, least CPU wins.
#
# Stage 1 was a vertex-cover branch-and-bound (branch on a
# highest-degree vertex, maximal-matching lower bound).  Measured on
# the kit's practice batch it took 6.68 s -- over the 1.9 s cap -- so
# stage 2 (this version) solves the complement problem instead:
# minimum vertex cover = active vertices - maximum independent set,
# and a maximum independent set is a maximum clique of the complement
# graph.  Per connected component, after leaf reductions and a
# bipartite shortcut (Koenig: alpha = n - maximum matching) for
# sparse components, a bitset branch-and-bound (BBMC style) searches
# the complement: candidates are a Python int mask, a greedy colouring
# of the complement bounds how much a branch can still add, and a
# greedy independent set (lowest degree first) seeds the incumbent.
# Measured stage 2: practice batch ~46 ms of solver time on the build
# machine, every kit example exact.

BITS = [1 << i for i in range(40)]


def alpha_bbmc(adj, mask, init):
    """Maximum clique size of the complement of adj[mask], >= init."""
    H = [mask & ~adj[v] & ~BITS[v] for v in range(len(adj))]
    best = init

    def expand(depth, cand):
        nonlocal best
        # Greedy colouring of the complement graph on cand: vertices
        # sharing a colour form a clique of the original graph, so at
        # most one of them can join an independent set.
        verts = []
        colors = []
        bits = []
        va = verts.append
        ca = colors.append
        ba = bits.append
        color = 0
        rest = cand
        while rest:
            color += 1
            avail = rest
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                va(v)
                ca(color)
                ba(lsb)
                rest &= ~lsb
                avail &= ~lsb
                avail &= ~H[v]
        for i in range(len(verts) - 1, -1, -1):
            if depth + colors[i] <= best:
                return
            v = verts[i]
            nxt = cand & H[v]
            if nxt:
                expand(depth + 1, nxt)
            elif depth + 1 > best:
                best = depth + 1
            cand &= ~bits[i]

    expand(0, mask)
    return best


def bipartite_alpha(adj, mask, verts):
    """Alpha if the component is bipartite, else None (Koenig)."""
    n = len(adj)
    color = [-1] * n
    for s in verts:
        if color[s] >= 0:
            continue
        color[s] = 0
        stack = [s]
        while stack:
            v = stack.pop()
            cv = color[v] ^ 1
            nbrs = adj[v] & mask
            while nbrs:
                lsb = nbrs & -nbrs
                u = lsb.bit_length() - 1
                nbrs ^= lsb
                cu = color[u]
                if cu < 0:
                    color[u] = cv
                    stack.append(u)
                elif cu != cv:
                    return None
    left = [v for v in verts if color[v] == 0]
    if len(left) * 2 > len(verts):
        left = [v for v in verts if color[v] == 1]
    ladj = {}
    for v in left:
        lst = []
        nbrs = adj[v] & mask
        while nbrs:
            lsb = nbrs & -nbrs
            lst.append(lsb.bit_length() - 1)
            nbrs ^= lsb
        ladj[v] = lst
    match_r = [-1] * n
    seen = [0] * n
    stamp = 0

    def try_k(v):
        for u in ladj[v]:
            if seen[u] == stamp:
                continue
            seen[u] = stamp
            w = match_r[u]
            if w < 0 or try_k(w):
                match_r[u] = v
                return True
        return False

    matching = 0
    for v in left:
        stamp += 1
        if try_k(v):
            matching += 1
    return len(verts) - matching


def graph_cover(adj, n):
    """Minimum vertex cover size of one graph given by adjacency masks."""
    degs = list(map(int.bit_count, adj))
    active = 0
    for v in range(n):
        if degs[v]:
            active |= BITS[v]
    if not active:
        return 0
    alpha = 0
    rest = active
    while rest:
        # Flood-fill one connected component with bitsets.
        seed = rest & -rest
        comp = seed
        frontier = seed
        while frontier:
            nxt = 0
            f = frontier
            while f:
                lsb = f & -f
                nxt |= adj[lsb.bit_length() - 1]
                f ^= lsb
            frontier = nxt & rest & ~comp
            comp |= frontier
        rest &= ~comp
        mask = comp
        verts = [v for v in range(n) if mask >> v & 1]
        trimmed = False
        if min(degs[v] for v in verts) <= 1:
            # Leaf reduction: a degree-<=1 vertex v can always be in
            # some maximum independent set, so take v and drop v plus
            # its neighbour; repeat as new leaves appear.
            d = degs[:]
            removed = 0
            stack = [v for v in verts if d[v] <= 1]
            while stack:
                v = stack.pop()
                if removed >> v & 1:
                    continue
                nbrs = adj[v] & mask & ~removed
                if nbrs.bit_count() > 1:
                    continue
                alpha += 1
                kill = BITS[v] | nbrs
                removed |= kill
                k = kill
                while k:
                    lsb = k & -k
                    x = lsb.bit_length() - 1
                    k ^= lsb
                    nb = adj[x] & mask & ~removed
                    while nb:
                        l2 = nb & -nb
                        u = l2.bit_length() - 1
                        nb ^= l2
                        d[u] -= 1
                        if d[u] <= 1:
                            stack.append(u)
            if removed:
                trimmed = True
                mask &= ~removed
                if not mask:
                    continue
                verts = [v for v in verts if mask >> v & 1]
        cnt = len(verts)
        if trimmed:
            e2 = sum((adj[v] & mask).bit_count() for v in verts)
        else:
            e2 = sum(degs[v] for v in verts)
        if e2 <= 10 * cnt:
            a = bipartite_alpha(adj, mask, verts)
            if a is not None:
                alpha += a
                continue
        init = 0
        if cnt >= 16:
            # Greedy independent set, lowest degree first.
            if trimmed:
                order = sorted(verts,
                               key=lambda v: (adj[v] & mask).bit_count())
            else:
                order = sorted(verts, key=degs.__getitem__)
            blocked = 0
            for v in order:
                if not blocked >> v & 1:
                    init += 1
                    blocked |= adj[v] | BITS[v]
        alpha += alpha_bbmc(adj, mask, init)
    return active.bit_count() - alpha


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    pos = 1
    out = []
    for _ in range(nums[0]):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        end = pos + 2 * m
        for u, v in zip(nums[pos:end:2], nums[pos + 1:end:2]):
            adj[u] |= BITS[v]
            adj[v] |= BITS[u]
        pos = end
        out.append(str(graph_cover(adj, n)))
    return "\n".join(out) + "\n"


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as f:
            data = f.read()
        ans = solve(data)
        out = "/output/" + (name[:-3] + ".out" if name.endswith(".in")
                             else name + ".out")
        with open(out, "w") as f:
            f.write(ans)
    else:
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
