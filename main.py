import os
import sys

BIT = [1 << i for i in range(40)]
sys.setrecursionlimit(10000)


def _alpha_bbmc(adj, mask, incumbent):
    """Maximum independent set size of mask = max clique in complement.

    Bitset branch-and-bound (BBMC style): greedy colouring of the
    complement graph gives the bound.  In the original graph a colour
    class is a clique, so while colouring, the vertices that may still
    join the current class are the original neighbours of the vertex
    just coloured.
    """
    best = 0
    if incumbent:
        # Greedy independent set, always taking a minimum-degree vertex.
        m = mask
        cnt = 0
        while m:
            bv = -1
            bd = 99
            mm = m
            while mm:
                b = mm & -mm
                v = b.bit_length() - 1
                mm ^= b
                d = (adj[v] & m).bit_count()
                if d < bd:
                    bd = d
                    bv = v
            cnt += 1
            m &= ~((adj[bv] & m) | BIT[bv])
        best = cnt

    def expand(mask, depth):
        nonlocal best
        verts = []
        colors = []
        va = verts.append
        ca = colors.append
        color = 0
        p = mask
        while p:
            color += 1
            avail = p
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                va(v)
                ca(color)
                p &= ~lsb
                avail &= ~lsb
                avail &= adj[v]
        for i in range(len(verts) - 1, -1, -1):
            if depth + colors[i] <= best:
                return
            v = verts[i]
            new = mask & ~adj[v] & ~BIT[v]
            if new:
                expand(new, depth + 1)
            elif depth + 1 > best:
                best = depth + 1
            mask &= ~BIT[v]

    expand(mask, 0)
    return best


def _alpha_branch(adj, mask):
    """Maximum independent set size by branch-and-reduce.

    Vertices of degree <= 1 are always taken; otherwise branch on a
    maximum-degree vertex (take it, or drop it).
    """

    def mis(mask):
        add = 0
        while mask:
            best = -1
            bestd = -1
            leaf = -1
            m = mask
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                d = (adj[v] & mask).bit_count()
                if d <= 1:
                    leaf = v
                    break
                if d > bestd:
                    bestd = d
                    best = v
            if leaf >= 0:
                add += 1
                mask &= ~((adj[leaf] & mask) | BIT[leaf])
                continue
            a = 1 + mis(mask & ~((adj[best] & mask) | BIT[best]))
            b = mis(mask & ~BIT[best])
            return add + (a if a > b else b)
        return add

    return mis(mask)


def _bipartite_matching(adj, mask):
    """Size of a maximum matching if the induced subgraph is bipartite,
    else -1.  By Koenig's theorem the matching size is then the size
    of a minimum vertex cover."""
    color0 = 0
    color1 = 0
    seen = 0
    rest = mask
    while rest:
        first = rest & -rest
        color0 |= first
        seen |= first
        frontier = first
        side = 0
        while frontier:
            nxt = 0
            m = frontier
            while m:
                b = m & -m
                v = b.bit_length() - 1
                m ^= b
                nxt |= adj[v]
            nxt &= mask
            if nxt & (color0 if side == 0 else color1):
                return -1
            new = nxt & ~seen
            if side == 0:
                color1 |= new
            else:
                color0 |= new
            seen |= new
            frontier = new
            side ^= 1
        rest = mask & ~seen

    match = {}

    def try_k(u, vis):
        m = adj[u] & mask
        while m:
            b = m & -m
            w = b.bit_length() - 1
            m ^= b
            if w in vis:
                continue
            vis.add(w)
            if w not in match or try_k(match[w], vis):
                match[w] = u
                return True
        return False

    cnt = 0
    m = color0
    while m:
        b = m & -m
        v = b.bit_length() - 1
        m ^= b
        if try_k(v, set()):
            cnt += 1
    return cnt


def solve_one(n, adj):
    """Exact minimum vertex cover size of one graph."""
    mask = (1 << n) - 1
    deg_sum = 0
    for a in adj:
        deg_sum += a.bit_count()
    if deg_sum == 0:
        return 0

    # Leaf kernelisation for the independent set: a vertex of degree
    # <= 1 can always be taken, removing it and its neighbour.
    alpha = 0
    m = mask
    while m:
        found = False
        mm = m
        while mm:
            b = mm & -mm
            v = b.bit_length() - 1
            mm ^= b
            nb = adj[v] & m
            if nb.bit_count() <= 1:
                alpha += 1
                m &= ~(nb | b)
                found = True
                break
        if not found:
            break
    if not m:
        return n - alpha

    # Sparse cores are often bipartite (forests, grids, crowns, ...),
    # where Koenig's theorem finishes the job with one matching.
    core_deg = 0
    mm = m
    while mm:
        b = mm & -mm
        v = b.bit_length() - 1
        mm ^= b
        core_deg += (adj[v] & m).bit_count()
    if core_deg <= 8 * m.bit_count():
        bc = _bipartite_matching(adj, m)
        if bc >= 0:
            # alpha_total = alpha + (core size - bc); cover = n - that.
            return n - alpha - m.bit_count() + bc

    # Solve each connected component of the remaining core apart.
    rest = m
    while rest:
        lsb = rest & -rest
        comp = lsb
        frontier = lsb
        while frontier:
            nxt = 0
            mm = frontier
            while mm:
                b = mm & -mm
                v = b.bit_length() - 1
                mm ^= b
                nxt |= adj[v]
            frontier = nxt & rest & ~comp
            comp |= frontier
        rest &= ~comp
        sz = comp.bit_count()
        if sz == 1:
            alpha += 1
            continue
        ds = 0
        mindeg = 99
        mm = comp
        while mm:
            b = mm & -mm
            v = b.bit_length() - 1
            mm ^= b
            d = (adj[v] & comp).bit_count()
            ds += d
            if d < mindeg:
                mindeg = d
        # Regular / denser cores: complement-clique colouring bound
        # wins.  Sparse irregular cores: branch-and-reduce wins.
        if mindeg >= 3 or ds >= 13 * sz // 2:
            alpha += _alpha_bbmc(adj, comp, ds <= 7 * sz)
        else:
            alpha += _alpha_branch(adj, comp)
    return n - alpha


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as f:
            data = f.read()
    else:
        name = None
        data = sys.stdin.buffer.read()

    nums = list(map(int, data.split()))
    out = []
    if nums:
        i = 1
        bit = BIT
        for _ in range(nums[0]):
            n = nums[i]
            m = nums[i + 1]
            i += 2
            adj = [0] * n
            for _ in range(m):
                u = nums[i]
                v = nums[i + 1]
                i += 2
                if u != v:
                    adj[u] |= bit[v]
                    adj[v] |= bit[u]
            out.append(str(solve_one(n, adj)))
    text = "\n".join(out)
    if text:
        text += "\n"
    if name is not None:
        stem = name[:-3] if name.endswith(".in") else name
        with open("/output/" + stem + ".out", "w") as f:
            f.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
