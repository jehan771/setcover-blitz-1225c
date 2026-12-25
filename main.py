import os
import sys


class _Budget(Exception):
    pass


def solve_one(U, masks):
    full0 = (1 << U) - 1
    uniq = set()
    union = 0
    for m in masks:
        if m:
            uniq.add(m)
            union |= m
    if union != full0:
        return -1
    ms = sorted(uniq, key=int.bit_count, reverse=True)
    if ms[0].bit_count() != ms[-1].bit_count():
        # drop subsets contained in a larger subset
        kept = []
        for m in ms:
            sm = m.bit_count()
            for k in kept:
                if k.bit_count() > sm and m & ~k == 0:
                    break
            else:
                kept.append(m)
        ms = kept
    if ms[0] == full0:
        return 1

    cand = [[] for _ in range(U)]
    deg = [0] * U
    conflict = [0] * U
    candmask = [0] * U
    for j, m in enumerate(ms):
        x = m
        bit_j = 1 << j
        while x:
            b = x & -x
            e = b.bit_length() - 1
            cand[e].append(m)
            deg[e] += 1
            conflict[e] |= m
            candmask[e] |= bit_j
            x ^= b

    full = full0
    if min(deg) <= 3:
        # implied elements: if every subset covering a also covers b
        # (a earlier in degree order), b needs no separate covering.
        drop = 0
        order = sorted(range(U), key=lambda e: deg[e])
        for ai, a in enumerate(order):
            ca = candmask[a]
            for b in order[ai + 1:]:
                if ca & ~candmask[b] == 0:
                    drop |= 1 << b
        full &= ~drop

    ds = sorted(deg)
    thr = ds[int(len(ds) * 0.34)]
    hard = 0
    for e in range(U):
        if deg[e] <= thr:
            hard |= 1 << e
    static_hard = {m: (m & hard).bit_count() for m in ms}
    maxsz = ms[0].bit_count()

    # upper bounds: two greedy variants
    ub = 999
    best_cover = []
    for mode in (0, 1):
        rem = full
        cov = []
        while rem:
            best = 0
            bs = -1
            if mode == 0:
                for m in ms:
                    s = (m & rem).bit_count()
                    if s > bs:
                        bs = s
                        best = m
            else:
                for m in ms:
                    g = m & rem
                    s = g.bit_count() * 64 + (g & hard).bit_count()
                    if s > bs:
                        bs = s
                        best = m
            rem &= ~best
            cov.append(best)
        if len(cov) < ub:
            ub = len(cov)
            best_cover = cov

    # lower bounds: largest-subset sizes, and a conflict packing
    pref = 0
    lb = 0
    need = full.bit_count()
    for m in ms:
        pref += m.bit_count()
        lb += 1
        if pref >= need:
            break
    conf_order_e = sorted(range(U), key=lambda e: conflict[e].bit_count())
    r = full
    c = 0
    for e in conf_order_e:
        if r >> e & 1:
            c += 1
            r &= ~conflict[e]
            if not r:
                break
    if c > lb:
        lb = c
    if lb >= ub:
        return ub

    # beam search (width 8) for a cover smaller than ub
    if ub > 2:
        states = [full]
        depth = 0
        while states and depth < ub - 1:
            depth += 1
            nxt = set()
            for rem in states:
                for m in ms:
                    if m & rem:
                        rr = rem & ~m
                        if rr == 0:
                            ub = depth
                            states = []
                            break
                        if depth + (-(-rr.bit_count() // maxsz)) < ub:
                            nxt.add(rr)
                if not states:
                    break
            if not states:
                break
            states = sorted(nxt, key=int.bit_count)[:8]
        if lb >= ub:
            return ub

    order_bits = [(1 << e, cand[e]) for e in sorted(range(U), key=lambda e: deg[e])]
    conf_pairs = [(1 << e, conflict[e]) for e in conf_order_e]
    all_cand = (1 << len(ms)) - 1

    def search(rem, k, budget):
        """Exact decision: can rem be covered by k subsets?
        budget is None for the systematic search, else a one-element
        list with a node budget (raises _Budget when exhausted)."""
        if not rem:
            return True
        if k == 1:
            x = rem
            inter = all_cand
            while x:
                b = x & -x
                inter &= candmask[b.bit_length() - 1]
                x ^= b
                if not inter:
                    return False
            return True
        if budget is not None:
            budget[0] -= 1
            if budget[0] < 0:
                raise _Budget()
        pc = rem.bit_count()
        if pc > k * maxsz:
            return False
        if budget is None:
            prev = failed.get(rem)
            if prev is not None and prev >= k:
                return False
            if nodes[0] >= 5000 and pc > k * maxsz - 24:
                gains = sorted(((m & rem).bit_count() for m in ms), reverse=True)
                if sum(gains[:k]) < pc:
                    failed[rem] = k
                    return False
        else:
            prev = None
        # conflict-packing lower bound
        r = rem
        c = 0
        for bit, conf in conf_pairs:
            if r & bit:
                c += 1
                if c > k:
                    break
                r &= ~conf
                if not r:
                    break
        if c > k:
            if budget is None and (prev is None or k > prev):
                failed[rem] = k
            return False
        # branch on the uncovered element with fewest covering subsets
        opts = None
        for bit, cd in order_bits:
            if rem & bit:
                opts = cd
                break
        if len(opts) == 1:
            if search(rem & ~opts[0], k - 1, budget):
                return True
            if budget is None and (prev is None or k > prev):
                failed[rem] = k
            return False
        min_gain = pc - (k - 1) * maxsz
        tmp = sorted(
            [((gm := m & rem).bit_count() * 64 + static_hard[m], gm) for m in opts],
            reverse=True,
        )
        kept2 = []
        for _, gm in tmp:
            if gm.bit_count() < min_gain:
                continue
            for km in kept2:
                if gm & ~km == 0:
                    break
            else:
                kept2.append(gm)
        for gm in kept2:
            if gm == rem:
                return True
            if budget is None:
                nodes[0] += 1
            if search(rem & ~gm, k - 1, budget):
                return True
        if budget is None and (prev is None or k > prev):
            failed[rem] = k
        return False

    # large-neighbourhood improvement of the greedy cover:
    # remove 3 subsets, try to re-cover what they alone covered with 2.
    if len(best_cover) == ub and ub > lb and ub >= 3:
        cov = best_cover
        priv = []
        for i, m in enumerate(cov):
            others = 0
            for j, mm in enumerate(cov):
                if j != i:
                    others |= mm
            priv.append((m & ~others).bit_count())
        pool = sorted(range(len(cov)), key=lambda i: priv[i])[:6]
        triples = []
        for a in range(len(pool)):
            for b in range(a + 1, len(pool)):
                for d in range(b + 1, len(pool)):
                    combo = (pool[a], pool[b], pool[d])
                    triples.append((priv[combo[0]] + priv[combo[1]] + priv[combo[2]], combo))
        triples = sorted(triples)
        for _, combo in triples[:12]:
            rest = 0
            for j, mm in enumerate(cov):
                if j not in combo:
                    rest |= mm
            need_mask = full & ~rest
            if not need_mask:
                ub -= 3
                break
            try:
                if search(need_mask, 2, [200]):
                    ub -= 1
                    break
            except _Budget:
                pass
        if lb >= ub:
            return ub

    failed = {}
    nodes = [0]
    for k in range(lb, ub):
        if search(full, k, None):
            return k
    return ub


def main():
    data = None
    out_path = None
    try:
        names = os.listdir('/input')
    except OSError:
        names = []
    for name in names:
        if name.endswith('.in'):
            with open('/input/' + name, 'rb') as f:
                data = f.read()
            out_path = '/output/' + name[:-3] + '.out'
            break
    if data is None:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    if not nums:
        return
    t = nums[0]
    i = 1
    out = []
    for _ in range(t):
        U = nums[i]
        M = nums[i + 1]
        i += 2
        masks = []
        for _ in range(M):
            k = nums[i]
            i += 1
            m = 0
            for e in nums[i:i + k]:
                m |= 1 << e
            i += k
            masks.append(m)
        out.append(str(solve_one(U, masks)))
    text = '\n'.join(out) + '\n'
    if out_path is not None:
        with open(out_path, 'w') as f:
            f.write(text)
    else:
        sys.stdout.write(text)


if __name__ == '__main__':
    main()
