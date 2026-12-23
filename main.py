import os
import sys
sys.setrecursionlimit(10000)


def solve_exact_cover(R, C, anchored, chosen):
    """Knuth's Algorithm X (DLX) over one column per cell.

    Every placement contains exactly one clue cell and no placement of
    another clue covers that cell, so covering every cell exactly once
    automatically places each clue's rectangle exactly once.
    """
    rows = [p for lst in anchored for p in lst]
    N = R * C
    # Node 0 is the root; nodes 1..N are the cell columns.
    L = [N] + list(range(N))
    Rr = list(range(1, N + 1)) + [0]
    U = list(range(N + 1))
    D = list(range(N + 1))
    COL = list(range(N + 1))
    ROW = [-1] * (N + 1)
    S = [0] * (N + 1)
    for ri, p in enumerate(rows):
        first = prev = None
        m = p[0]
        while m:
            lsb = m & -m
            col = lsb.bit_length()  # cell index + 1
            m ^= lsb
            node = len(L)
            L.append(node)
            Rr.append(node)
            U.append(U[col])
            D.append(col)
            COL.append(col)
            ROW.append(ri)
            D[U[col]] = node
            U[col] = node
            S[col] += 1
            if first is None:
                first = node
            else:
                L[node] = prev
                Rr[prev] = node
            prev = node
        L[first] = prev
        Rr[prev] = first

    def cover(c):
        L[Rr[c]] = L[c]
        Rr[L[c]] = Rr[c]
        i = D[c]
        while i != c:
            j = Rr[i]
            while j != i:
                D[U[j]] = D[j]
                U[D[j]] = U[j]
                S[COL[j]] -= 1
                j = Rr[j]
            i = D[i]

    def uncover(c):
        i = U[c]
        while i != c:
            j = L[i]
            while j != i:
                S[COL[j]] += 1
                D[U[j]] = j
                U[D[j]] = j
                j = L[j]
            i = U[i]
        L[Rr[c]] = c
        Rr[L[c]] = c

    def search():
        if Rr[0] == 0:
            return True
        # Branch on the uncovered cell with fewest placements left.
        c = Rr[0]
        best = S[c]
        j = Rr[c]
        while j != 0:
            if S[j] < best:
                best = S[j]
                c = j
                if best == 0:
                    break
            j = Rr[j]
        if best == 0:
            return False
        cover(c)
        i = D[c]
        while i != c:
            p = rows[ROW[i]]
            chosen[p[1]] = p
            j = Rr[i]
            while j != i:
                cover(COL[j])
                j = Rr[j]
            if search():
                return True
            j = L[i]
            while j != i:
                uncover(COL[j])
                j = L[j]
            i = D[i]
        uncover(c)
        return False

    search()


def solve(R, C, vals):
    # clues in reading order; label = index in this order
    clues = []
    for i, v in enumerate(vals):
        if v:
            clues.append((i // C, i % C, v))
    K = len(clues)

    # 2D prefix sum of clue counts, for O(1) "no other clue inside" checks
    ps = [[0] * (C + 1) for _ in range(R + 1)]
    for r in range(R):
        rowsum = 0
        base = r * C
        psr = ps[r]
        psr1 = ps[r + 1]
        for c in range(C):
            if vals[base + c]:
                rowsum += 1
            psr1[c + 1] = psr[c + 1] + rowsum

    # Anchored placements: anchored[cell] holds every valid rectangle whose
    # top-left corner is `cell`, as (mask, clue_index, r1, c1, r2, c2).
    # Generating clues in ascending area order leaves each anchored list
    # sorted by area ascending, which the corner search tries first.
    anchored = [[] for _ in range(R * C)]
    order = sorted(range(K), key=lambda k: clues[k][2])
    for k in order:
        r, c, area = clues[k]
        h = 1
        while h <= area:
            if area % h == 0:
                w = area // h
                if h <= R and w <= C:
                    seg = (1 << w) - 1
                    # mask of an h-row rectangle starting at column 0, row 0
                    colmask = 0
                    for rr in range(h):
                        colmask |= seg << (rr * C)
                    r_lo = r - h + 1
                    if r_lo < 0:
                        r_lo = 0
                    r_hi = r if r < R - h else R - h
                    c_lo = c - w + 1
                    if c_lo < 0:
                        c_lo = 0
                    c_hi = c if c < C - w else C - w
                    for r1 in range(r_lo, r_hi + 1):
                        r2 = r1 + h
                        top = ps[r1]
                        bot = ps[r2]
                        rowbase = r1 * C
                        for c1 in range(c_lo, c_hi + 1):
                            c2 = c1 + w
                            if bot[c2] - top[c2] - bot[c1] + top[c1] == 1:
                                mask = colmask << (rowbase + c1)
                                anchored[rowbase + c1].append(
                                    (mask, k, r1, c1, r2, c2))
            h += 1

    full = (1 << (R * C)) - 1
    chosen = [None] * K

    # Fill from the first empty cell (reading order). Any rectangle covering
    # it must have its top-left corner exactly there: extending up or left
    # would cover an already filled cell. So branching is only over the
    # anchored placements of that cell that avoid the occupied mask.
    # A deterministic node budget guards the tail: a puzzle that is hard
    # for this corner order falls back to exact cover (below), whose
    # branching on the scarcest cell behaves very differently.
    budget = [250000]

    def search(occ):
        if occ == full:
            return True
        budget[0] -= 1
        if budget[0] < 0:
            raise RecursionError
        inv = ~occ & full
        cell = (inv & -inv).bit_length() - 1
        for p in anchored[cell]:
            if not p[0] & occ:
                chosen[p[1]] = p
                if search(occ | p[0]):
                    return True
        return False

    try:
        search(0)
    except RecursionError:
        solve_exact_cover(R, C, anchored, chosen)

    labels = [[0] * C for _ in range(R)]
    for k in range(K):
        _, _, r1, c1, r2, c2 = chosen[k]
        for r in range(r1, r2):
            row = labels[r]
            for c in range(c1, c2):
                row[c] = k
    return labels


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for fn in os.listdir(in_dir):
        if fn.endswith(".in"):
            name = fn
            break
    if name is None:
        name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = list(map(int, f.read().split()))
    R, C = data[0], data[1]
    labels = solve(R, C, data[2:2 + R * C])
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, out_name), "w") as f:
        f.write("\n".join(" ".join(map(str, row)) for row in labels) + "\n")


if __name__ == "__main__":
    main()
