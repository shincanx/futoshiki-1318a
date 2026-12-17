import os

# Candidate values of a cell are a bitmask: bit v set means value v is still
# possible.  TRIM_GT[m] keeps only values above m's smallest value (for the
# larger side of an inequality), TRIM_LT[m] only values below m's largest.
POP = [m.bit_count() for m in range(512)]
TRIM_GT = [~(((m & -m) << 1) - 1) if m else 0 for m in range(512)]
TRIM_LT = [(1 << (m.bit_length() - 1)) - 1 if m else 0 for m in range(512)]
VALSTR = [""] * 512
for _v in range(1, 9):
    VALSTR[1 << _v] = str(_v)

_CACHE = {}
_INQ = [0] * 64
_CUR = 0


def _tables(n):
    t = _CACHE.get(n)
    if t is None:
        peers = []
        unit_bits = []
        for r in range(n):
            for c in range(n):
                ps = [r * n + cc for cc in range(n) if cc != c]
                ps += [rr * n + c for rr in range(n) if rr != r]
                peers.append(tuple(ps))
                unit_bits.append((1 << r) | (1 << (n + c)))
        units = []
        for r in range(n):
            units.append(tuple(r * n + c for c in range(n)))
        for c in range(n):
            units.append(tuple(r * n + c for r in range(n)))
        t = (tuple(peers), tuple(units), (1 << (n + 1)) - 2, tuple(unit_bits))
        _CACHE[n] = t
    return t


def _propagate(dom, stack, peers, lt, gt, unit_bits):
    """Queue propagation; returns a bitmask of rows/columns that changed,
    or -1 on contradiction.  A singleton leaves its row and column; an
    inequality a < b trims b above a's smallest value and a below b's
    largest, so bounds travel through empty cells."""
    global _CUR
    _CUR += 1
    cur = _CUR
    inq = _INQ
    for i in stack:
        inq[i] = cur
    dirty = 0
    while stack:
        i = stack.pop()
        inq[i] = 0
        dirty |= unit_bits[i]
        m = dom[i]
        if m & (m - 1) == 0:
            nm = ~m
            for p in peers[i]:
                pm = dom[p]
                if pm & m:
                    pm &= nm
                    if not pm:
                        return -1
                    dom[p] = pm
                    if inq[p] != cur:
                        inq[p] = cur
                        stack.append(p)
        keep = TRIM_GT[m]
        for j in lt[i]:
            jm = dom[j]
            jm2 = jm & keep
            if jm2 != jm:
                if not jm2:
                    return -1
                dom[j] = jm2
                if inq[j] != cur:
                    inq[j] = cur
                    stack.append(j)
        keep = TRIM_LT[m]
        for j in gt[i]:
            jm = dom[j]
            jm2 = jm & keep
            if jm2 != jm:
                if not jm2:
                    return -1
                dom[j] = jm2
                if inq[j] != cur:
                    inq[j] = cur
                    stack.append(j)
    return dirty


def _search(dom, peers, units, full, lt, gt, deg, unit_bits, dirty,
            bestpossible):
    pop = POP
    while True:
        # Branch cell: fewest candidates, most inequalities as tie-break.
        best = -1
        bestscore = 9999
        for i, m in enumerate(dom):
            c = pop[m]
            if c > 1:
                score = (c << 6) - deg[i]
                if score < bestscore:
                    bestscore = score
                    best = i
                    if score <= bestpossible:
                        break
        if best < 0:
            return dom
        # Hidden singles in the rows/columns that changed since last time:
        # a value fitting in only one cell of a unit must go there.
        stack = []
        d = dirty
        while d:
            u = (d & -d).bit_length() - 1
            d &= d - 1
            unit = units[u]
            once = 0
            twice = 0
            singles = 0
            for i in unit:
                m = dom[i]
                twice |= once & m
                once |= m
                if m & (m - 1) == 0:
                    singles |= m
            if once != full:
                return None
            h = once & ~twice & ~singles
            while h:
                b = h & -h
                h ^= b
                for i in unit:
                    if dom[i] & b:
                        if dom[i] != b:
                            if dom[i] & (dom[i] - 1) == 0:
                                return None
                            dom[i] = b
                            stack.append(i)
                        break
        if not stack:
            break
        dirty = _propagate(dom, stack, peers, lt, gt, unit_bits)
        if dirty < 0:
            return None
    m = dom[best]
    while m:
        b = 1 << (m.bit_length() - 1)
        m ^= b
        nd = dom[:]
        nd[best] = b
        dirty = _propagate(nd, [best], peers, lt, gt, unit_bits)
        if dirty >= 0:
            r = _search(nd, peers, units, full, lt, gt, deg, unit_bits,
                        dirty, bestpossible)
            if r is not None:
                return r
    return None


def _solve_one(n, givens, nums, pos, k):
    peers, units, full, unit_bits = _tables(n)
    size = n * n
    row_used = [0] * n
    col_used = [0] * n
    i = 0
    for r in range(n):
        ru = 0
        for c in range(n):
            v = givens[i]
            if v:
                b = 1 << v
                ru |= b
                col_used[c] |= b
            i += 1
        row_used[r] = ru
    dom = [0] * size
    stack = []
    seen = bytearray(size)
    i = 0
    for r in range(n):
        base = full & ~row_used[r]
        for c in range(n):
            v = givens[i]
            if v:
                dom[i] = 1 << v
                seen[i] = 1
                stack.append(i)
            else:
                dom[i] = base & ~col_used[c]
            i += 1
    lt = [[] for _ in range(size)]
    gt = [[] for _ in range(size)]
    for _ in range(k):
        a = nums[pos] * n + nums[pos + 1]
        b = nums[pos + 2] * n + nums[pos + 3]
        pos += 4
        lt[a].append(b)
        gt[b].append(a)
        if not seen[a]:
            seen[a] = 1
            stack.append(a)
        if not seen[b]:
            seen[b] = 1
            stack.append(b)
    deg = [len(lt[i]) + len(gt[i]) for i in range(size)]
    if _propagate(dom, stack, peers, lt, gt, unit_bits) < 0:
        return dom
    return _search(dom, peers, units, full, lt, gt, deg, unit_bits,
                   (1 << (2 * n)) - 1, (2 << 6) - max(deg))


def solve_batch(data):
    nums = list(map(int, data.split()))
    pos = 1
    out = []
    for _ in range(nums[0]):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        givens = nums[pos:pos + n * n]
        pos += n * n
        dom = _solve_one(n, givens, nums, pos, k)
        pos += 4 * k
        vals = [VALSTR[m] for m in dom]
        for r in range(n):
            out.append(" ".join(vals[r * n:(r + 1) * n]))
    return "\n".join(out) + "\n"


if __name__ == "__main__":
    indir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    outdir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = os.listdir(indir)[0]
    with open(os.path.join(indir, name), "rb") as f:
        data = f.read()
    result = solve_batch(data)
    outname = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(outdir, outname), "w") as f:
        f.write(result)
