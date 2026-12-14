import os

IN_DIR = "/input"
OUT_DIR = "/output"

BIT = [1 << i for i in range(40)]
# Edge endpoints are always in 0..39; mapping the byte token through a
# small dict is measurably faster than int() per token.
TOKEN = {str(i).encode(): i for i in range(40)}


def matching_size(adj, left_mask, right_mask):
    """Maximum bipartite matching size; edges go left_mask -> right_mask."""
    # Iterate from the smaller side.
    if left_mask.bit_count() > right_mask.bit_count():
        left_mask, right_mask = right_mask, left_mask
    n = len(adj)
    match_r = [-1] * n
    match_l = [-1] * n
    matched_right = 0
    lefts = []
    m = left_mask
    while m:
        b = m & -m
        m ^= b
        lefts.append(b.bit_length() - 1)
    # Greedy maximal matching first; usually optimal or near it here.
    for u in lefts:
        avail = adj[u] & right_mask & ~matched_right
        if avail:
            v = (avail & -avail).bit_length() - 1
            match_r[v] = u
            match_l[u] = v
            matched_right |= 1 << v

    def augment(u, seen):
        nb = adj[u] & right_mask & ~seen
        while nb:
            b = nb & -nb
            nb ^= b
            v = b.bit_length() - 1
            seen |= b
            w = match_r[v]
            if w < 0 or augment(w, seen):
                match_r[v] = u
                match_l[u] = v
                return True
        return False

    size = 0
    for u in lefts:
        if match_l[u] >= 0 or augment(u, 0):
            size += 1
    return size


def mcs_alpha(adj, mask):
    """Maximum independent set size of the induced subgraph on mask.

    Maximum clique branch-and-bound (Tomita MCS style, bitsets) on the
    complement graph: greedy colouring of the complement (= clique cover
    of the original) gives the bound, vertices expand in reverse colour
    order.  Vertices are relabelled by ascending degree when that is
    expected to sharpen the colouring (non-regular, not too dense).
    """
    verts = []
    m = mask
    while m:
        b = m & -m
        m ^= b
        verts.append(b.bit_length() - 1)
    k = len(verts)
    if k == 0:
        return 0
    degs = [(adj[v] & mask).bit_count() for v in verts]
    avg_deg = sum(degs) / k
    spread = max(degs) - min(degs)
    order = None
    if k >= 12 and avg_deg <= 14.0 and spread >= 2:
        # Colouring meets low-degree vertices first, which measurably
        # tightens the bound on irregular graphs.
        order = [verts[j] for j in sorted(range(k), key=degs.__getitem__)]
    elif k >= 24 and 3.0 <= avg_deg <= 6.5 and spread <= 2:
        # Near-regular graph: degeneracy ordering of the complement
        # (repeatedly remove a maximum-degree vertex, colour in the
        # reverse order) cuts the search tree by roughly a third.
        deg_of = dict(zip(verts, degs))
        buckets = [0] * (max(degs) + 1)
        for v, d in zip(verts, degs):
            buckets[d] |= BIT[v]
        removed = 0
        seq = []
        d = max(degs)
        while len(seq) < k:
            while not buckets[d]:
                d -= 1
            b = buckets[d] & -buckets[d]
            v = b.bit_length() - 1
            buckets[d] ^= b
            seq.append(v)
            removed |= b
            nb = adj[v] & mask & ~removed
            while nb:
                bb = nb & -nb
                nb ^= bb
                u = bb.bit_length() - 1
                du = deg_of[u]
                buckets[du] ^= bb
                buckets[du - 1] |= bb
                deg_of[u] = du - 1
        order = seq[::-1]
    if order is not None:
        pos = [0] * len(adj)
        for i, v in enumerate(order):
            pos[v] = i
        new_adj = [0] * k
        for i, v in enumerate(order):
            nb = adj[v] & mask
            nm = 0
            while nb:
                b = nb & -nb
                nb ^= b
                nm |= BIT[pos[b.bit_length() - 1]]
            new_adj[i] = nm
        adj = new_adj
        mask = (1 << k) - 1
        degs = [new_adj[i].bit_count() for i in range(k)]
        verts = list(range(k))
        spread = max(degs) - min(degs)
    full = mask
    cadj = [full ^ a ^ BIT[i] for i, a in enumerate(adj)]
    # Greedy independent set (ascending degree) as the initial bound.
    # After relabelling the degrees are already ascending; for a regular
    # graph any order is the same.
    if degs == sorted(degs) or spread <= 1:
        greedy_order = verts
    else:
        greedy_order = [verts[j] for j in sorted(range(k), key=degs.__getitem__)]
    rest = mask
    best = 0
    for v in greedy_order:
        if (rest >> v) & 1:
            best += 1
            rest &= ~(adj[v] | (1 << v))
    best_box = [best]

    def expand(cands, depth, adj=adj, cadj=cadj, best_box=best_box):
        # Colour-sort candidates in the complement graph; pack each
        # (colour, vertex) pair into one int, colour in the high bits.
        order = []
        append = order.append
        uncoloured = cands
        colour = 0
        while uncoloured:
            colour += 1
            avail = uncoloured
            packed = colour << 6
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                append(packed | v)
                uncoloured ^= b
                avail &= adj[v]
        for x in reversed(order):
            if depth + (x >> 6) <= best_box[0]:
                return
            v = x & 63
            new_cands = cands & cadj[v]
            if new_cands:
                if depth + 1 + new_cands.bit_count() > best_box[0]:
                    expand(new_cands, depth + 1)
            elif depth + 1 > best_box[0]:
                best_box[0] = depth + 1
            cands &= ~BIT[v]

    expand(mask, 0)
    return best_box[0]


def reduce_strip(adj, mask):
    """Kernel reductions for maximum independent set.

    Repeatedly, for a vertex v in the remaining graph:
    - degree <= 1: v is in some optimum; take it, drop v and its
      neighbour.
    - degree 2 with adjacent neighbours: v is in some optimum (swap
      argument); take it, drop the triangle.
    - degree 2 with non-adjacent neighbours a, b: fold a and b into a
      single vertex (reusing v's slot) joined to all their neighbours;
      alpha grows by exactly one over the folded graph.
    - universal vertex: some optimum avoids it (unless it is alone);
      drop it.
    Returns (taken, remaining_mask, adjacency), where the adjacency
    list is a copy if folding mutated it.
    """
    taken = 0
    size = mask.bit_count()
    copied = False
    changed = True
    while changed and mask:
        changed = False
        m = mask
        while m:
            b = m & -m
            m ^= b
            if not mask & b:
                continue
            v = b.bit_length() - 1
            nb = adj[v] & mask
            d = nb.bit_count()
            if d <= 1:
                taken += 1
                mask &= ~(nb | b)
                size -= 1 + d
                changed = True
            elif d == 2:
                a_bit = nb & -nb
                b_bit = nb ^ a_bit
                a = a_bit.bit_length() - 1
                if adj[a] & b_bit:
                    taken += 1
                    mask &= ~(b | nb)
                    size -= 3
                else:
                    if not copied:
                        adj = list(adj)
                        copied = True
                    bnb = b_bit.bit_length() - 1
                    folded = (adj[a] | adj[bnb]) & mask & ~(b | nb)
                    adj[v] = folded
                    f = folded
                    while f:
                        fb = f & -f
                        f ^= fb
                        u = fb.bit_length() - 1
                        adj[u] = (adj[u] & ~nb) | b
                    taken += 1
                    mask &= ~nb
                    size -= 2
                changed = True
            elif d == size - 1 and size > 1:
                mask &= ~b
                size -= 1
                changed = True
    return taken, mask, adj


def solve_component(adj, mask, bipartite, left_mask, right_mask,
                    skip_leaf=False):
    """Minimum vertex cover size of one connected component."""
    if bipartite:
        return matching_size(adj, left_mask, right_mask)
    if skip_leaf:
        taken, core = 0, mask
    else:
        taken, core, adj = reduce_strip(adj, mask)
    alpha = taken + (mcs_alpha(adj, core) if core else 0)
    return mask.bit_count() - alpha


def solve_graph(adj, n):
    if n == 0:
        return 0
    full = (1 << n) - 1
    degs = [adj[v].bit_count() for v in range(n)]
    edge_count = sum(degs) // 2
    if edge_count == 0:
        return 0
    avg_deg = 2.0 * edge_count / n
    if avg_deg <= 8.0:
        # Full BFS: components plus a bipartiteness flag per component.
        unvisited = full
        total = 0
        while unvisited:
            seed = unvisited & -unvisited
            unvisited ^= seed
            left_mask = seed
            right_mask = 0
            frontier = seed
            side = 0
            bipartite = True
            while frontier:
                neighbours = 0
                f = frontier
                while f:
                    b = f & -f
                    f ^= b
                    neighbours |= adj[b.bit_length() - 1]
                if side == 0:
                    if neighbours & left_mask:
                        bipartite = False
                    nxt = neighbours & unvisited
                    right_mask |= nxt
                else:
                    if neighbours & right_mask:
                        bipartite = False
                    nxt = neighbours & unvisited
                    left_mask |= nxt
                unvisited &= ~nxt
                frontier = nxt
                side ^= 1
            comp_mask = left_mask | right_mask
            total += solve_component(
                adj, comp_mask, bipartite, left_mask, right_mask,
                skip_leaf=(comp_mask == full and min(degs) > 2
                           and max(degs) < n - 1))
        return total
    # Denser: a bipartite graph on n vertices has at most floor(n^2/4)
    # edges; only test bipartiteness when that is still possible.
    if edge_count <= (n * n) // 4:
        unvisited = full
        left_mask = 0
        right_mask = 0
        bipartite = True
        while unvisited and bipartite:
            seed = unvisited & -unvisited
            unvisited ^= seed
            left_mask |= seed
            frontier = seed
            side = 0
            while frontier and bipartite:
                neighbours = 0
                f = frontier
                while f:
                    b = f & -f
                    f ^= b
                    neighbours |= adj[b.bit_length() - 1]
                if side == 0:
                    if neighbours & left_mask:
                        bipartite = False
                        break
                    nxt = neighbours & unvisited
                    right_mask |= nxt
                else:
                    if neighbours & right_mask:
                        bipartite = False
                        break
                    nxt = neighbours & unvisited
                    left_mask |= nxt
                unvisited &= ~nxt
                frontier = nxt
                side ^= 1
        if bipartite:
            return matching_size(adj, left_mask, right_mask)
    if min(degs) <= 2 or max(degs) == n - 1:
        taken, core, adj = reduce_strip(adj, full)
    else:
        taken, core = 0, full
    alpha = taken + (mcs_alpha(adj, core) if core else 0)
    return n - alpha


def solve(data):
    toks = data.split()
    if not toks:
        return b""
    answers = []
    i = 1
    get = TOKEN.__getitem__
    for _ in range(int(toks[0])):
        n = int(toks[i])
        m = int(toks[i + 1])
        i += 2
        adj = [0] * n
        seg = list(map(get, toks[i:i + 2 * m]))
        i += 2 * m
        for u, v in zip(seg[::2], seg[1::2]):
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        answers.append(str(solve_graph(adj, n)))
    return ("\n".join(answers) + "\n").encode()


def main():
    names = os.listdir(IN_DIR)
    name = names[0]
    with open(os.path.join(IN_DIR, name), "rb") as fh:
        data = fh.read()
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(OUT_DIR, out_name), "wb") as fh:
        fh.write(solve(data))


if __name__ == "__main__":
    main()
