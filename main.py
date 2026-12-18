"""Futoshiki Blitz solver: value-plane SWAR propagation.

P[v] is a bitmask of the cells (bit r*9+c) that may still take value v+1.
Every grid-wide step is a handful of big-int operations:
  * singleton cells clear their value from row/column peers (sequential,
    so two same-value singletons in one unit are a contradiction);
  * inequality arc consistency for all adjacent edges at once, from
    cumulative LT/GT planes and eight edge-direction masks, swept only
    when a plane changed and only for values whose LT/GT changed;
  * row hidden singles from the SWAR non-lowest-candidate fold
    ((a|guard)-col0)&a, column hidden singles through a 3-stage SWAR
    transpose, only for values whose plane changed;
  * static inequality-chain bounds from neighbour-expansion masks.
Branching is MRV (exactly-2 cells from seen/twice/thrice folds).
"""
import gc
import os

gc.disable()

_cache = {}


def _struct(n):
    s = _cache.get(n)
    if s is None:
        col0 = ((1 << (9 * n)) - 1) // 511
        allm = col0 * ((1 << n) - 1)
        guard = col0 << 8
        # SWAR transpose stage masks over the full 8x8 board (closed forms).
        c4 = ((1 << 36) - 1) // 511
        am4 = 240 * c4
        bm4 = 15 * c4 << 36
        am2 = 204 * 513 * (1 + (1 << 36))
        bm2 = 51 * ((1 << 18) + (1 << 27)) * (1 + (1 << 36))
        am1 = 170 * (1 + (1 << 18) + (1 << 36) + (1 << 54))
        bm1 = 85 * ((1 << 9) + (1 << 27) + (1 << 45) + (1 << 63))
        all8 = (((1 << 72) - 1) // 511) * 255
        stages = (all8 & ~am4 & ~bm4, am4, bm4,
                  all8 & ~am2 & ~bm2, am2, bm2,
                  all8 & ~am1 & ~bm1, am1, bm1)
        pos = tuple((i // n) * 9 + (i % n) for i in range(n * n))
        inv = [0] * 72
        for i, p in enumerate(pos):
            inv[p] = i
        peer_table = tuple(
            ((((1 << n) - 1) << (9 * (idx // 9))) | (col0 << (idx % 9)))
            if idx // 9 < n and idx % 9 < n else 0
            for idx in range(72))
        s = (allm, col0, guard, stages, pos, tuple(inv), peer_table)
        _cache[n] = s
    return s


def main():
    in_dir = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
    out_dir = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), 'rb') as f:
        data = f.read()
    nums = list(map(int, data.split()))
    out_parts = []
    idx = 1
    for _ in range(nums[0]):
        n = nums[idx]
        k = nums[idx + 1]
        idx += 2
        allm, col0, guard, stages, pos, inv, peer_table = _struct(n)
        k40, a40, b40, k20, a20, b20, k10, a10, b10 = stages
        given_cells = 0
        given_mask = [0] * n
        for i in range(n * n):
            g = nums[idx + i]
            if g:
                bit = 1 << pos[i]
                given_cells |= bit
                given_mask[g - 1] |= bit
        idx += n * n
        hr = hl = vd = vu = 0
        other = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[idx], nums[idx + 1], nums[idx + 2], nums[idx + 3]
            idx += 4
            a = r1 * n + c1
            b = r2 * n + c2
            if b == a + 1 and c1 != n - 1:
                hr |= 1 << pos[a]
            elif b == a - 1 and c1 != 0:
                hl |= 1 << pos[b]
            elif b == a + n:
                vd |= 1 << pos[a]
            elif b == a - n:
                vu |= 1 << pos[b]
            else:
                other.append((pos[a], pos[b]))
        nhr, nhl, nvd, nvu = allm ^ hr, allm ^ hl, allm ^ vd, allm ^ vu
        nhr1, nhl1 = allm ^ (hr << 1), allm ^ (hl << 1)
        nvd9, nvu9 = allm ^ (vd << 9), allm ^ (vu << 9)
        has_ineq = hr or hl or vd or vu
        free = allm & ~given_cells
        planes = [free | given_mask[v] for v in range(n)]
        if has_ineq:
            s = allm
            for v in range(n):
                s = ((s & hr) << 1) | ((s >> 1) & hl) | ((s & vd) << 9) | ((s >> 9) & vu)
                if not s:
                    break
                planes[v] &= ~s
            s = allm
            for v in range(n - 1, -1, -1):
                s = ((s & hl) << 1) | ((s >> 1) & hr) | ((s & vu) << 9) | ((s >> 9) & vd)
                if not s:
                    break
                planes[v] &= ~s
        others = [tuple(u for u in range(n) if u != v) for v in range(n)]

        def search(planes, processed, dirty, prev_lt, prev_gt, ineq_dirty,
                   n=n, allm=allm, col0=col0, guard=guard,
                   hr=hr, hl=hl, vd=vd, vu=vu,
                   nhr=nhr, nhl=nhl, nvd=nvd, nvu=nvu,
                   nhr1=nhr1, nhl1=nhl1, nvd9=nvd9, nvu9=nvu9,
                   has_ineq=has_ineq, other=other, others=others,
                   k40=k40, a40=a40, b40=b40, k20=k20, a20=a20, b20=b20,
                   k10=k10, a10=a10, b10=b10, peer_table=peer_table):
            while True:
                # Singleton peer removal to fixpoint.
                while True:
                    seen = twice = 0
                    for p in planes:
                        twice |= seen & p
                        seen |= p
                    if seen != allm:
                        return None
                    singleton = seen & ~twice
                    new_single = singleton & ~processed
                    step_changed = False
                    if new_single:
                        processed |= new_single
                        for v in range(n):
                            a = planes[v] & new_single
                            while a:
                                bit = a & -a
                                a ^= bit
                                if not planes[v] & bit:
                                    return None
                                np_ = (planes[v] & ~peer_table[bit.bit_length() - 1]) | bit
                                if np_ != planes[v]:
                                    planes[v] = np_
                                    dirty |= 1 << v
                                    ineq_dirty |= 1 << v
                                    step_changed = True
                    if not step_changed:
                        break
                # One inequality arc sweep, only if a plane changed.
                ineq_changed = False
                if has_ineq and ineq_dirty:
                    ineq_dirty = 0
                    lt = [0] * n
                    acc = 0
                    for v in range(n):
                        lt[v] = acc
                        acc |= planes[v]
                    gt = [0] * n
                    acc = 0
                    for v in range(n - 1, -1, -1):
                        gt[v] = acc
                        acc |= planes[v]
                    for v in range(n):
                        if lt[v] == prev_lt[v] and gt[v] == prev_gt[v]:
                            continue
                        restr = ((nhr | (gt[v] >> 1)) & (nhl | (lt[v] >> 1))
                                 & (nvd | (gt[v] >> 9)) & (nvu | (lt[v] >> 9))
                                 & (nhr1 | (lt[v] << 1)) & (nhl1 | (gt[v] << 1))
                                 & (nvd9 | (lt[v] << 9)) & (nvu9 | (gt[v] << 9)))
                        np_ = planes[v] & restr
                        if np_ != planes[v]:
                            planes[v] = np_
                            dirty |= 1 << v
                            ineq_dirty |= 1 << v
                            ineq_changed = True
                    prev_lt, prev_gt = lt, gt
                if other:
                    for pa, pb in other:
                        maxb = -1
                        mina = n
                        for v in range(n):
                            if planes[v] >> pb & 1:
                                maxb = v
                            if mina == n and planes[v] >> pa & 1:
                                mina = v
                        for v in range(n):
                            if v >= maxb and planes[v] >> pa & 1:
                                planes[v] &= ~(1 << pa)
                                dirty |= 1 << v
                                ineq_dirty |= 1 << v
                                ineq_changed = True
                            if v <= mina and planes[v] >> pb & 1:
                                planes[v] &= ~(1 << pb)
                                dirty |= 1 << v
                                ineq_dirty |= 1 << v
                                ineq_changed = True
                if ineq_changed:
                    continue
                # Hidden singles (rows + columns) for dirty values only.
                hs_changed = False
                todo = dirty
                dirty = 0
                v = 0
                while todo:
                    if todo & 1:
                        a = planes[v]
                        if a.bit_count() < n:
                            return None
                        m = ((a | guard) - col0) & a
                        y = m
                        y |= y >> 1
                        y |= y >> 2
                        y |= y >> 4
                        sole = a & ~((y & col0) * 255) & ~singleton
                        if sole:
                            for u in others[v]:
                                if planes[u] & sole:
                                    planes[u] &= ~sole
                                    dirty |= 1 << u
                                    ineq_dirty |= 1 << u
                                    hs_changed = True
                        t = (a & k40) | ((a & a40) << 32) | ((a & b40) >> 32)
                        t = (t & k20) | ((t & a20) << 16) | ((t & b20) >> 16)
                        t = (t & k10) | ((t & a10) << 8) | ((t & b10) >> 8)
                        m = ((t | guard) - col0) & t
                        y = m
                        y |= y >> 1
                        y |= y >> 2
                        y |= y >> 4
                        sole_t = t & ~((y & col0) * 255)
                        if sole_t:
                            s2 = (sole_t & k40) | ((sole_t & a40) << 32) | ((sole_t & b40) >> 32)
                            s2 = (s2 & k20) | ((s2 & a20) << 16) | ((s2 & b20) >> 16)
                            s2 = (s2 & k10) | ((s2 & a10) << 8) | ((s2 & b10) >> 8)
                            sole = s2 & ~singleton
                            if sole:
                                for u in others[v]:
                                    if planes[u] & sole:
                                        planes[u] &= ~sole
                                        dirty |= 1 << u
                                        ineq_dirty |= 1 << u
                                        hs_changed = True
                    todo >>= 1
                    v += 1
                if not hs_changed:
                    break
            # MRV branch: exactly-2 cells first.
            seen = twice = thrice = 0
            for p in planes:
                thrice |= twice & p
                twice |= seen & p
                seen |= p
            cell_mask = twice & ~thrice & allm
            if not cell_mask:
                b0 = b1 = b2 = b3 = 0
                for p in planes:
                    carry = b0 & p
                    b0 ^= p
                    carry2 = b1 & carry
                    b1 ^= carry
                    carry3 = b2 & carry2
                    b2 ^= carry2
                    b3 ^= carry3
                exactly = (b0 & b1 & ~b2 & ~b3, ~b0 & ~b1 & b2 & ~b3,
                           b0 & ~b1 & b2 & ~b3, ~b0 & b1 & b2 & ~b3,
                           b0 & b1 & b2 & ~b3, ~b0 & ~b1 & ~b2 & b3)
                for kk in range(n - 2):
                    cell_mask = exactly[kk] & allm
                    if cell_mask:
                        break
                if not cell_mask:
                    return planes
            bit = 1 << (cell_mask.bit_length() - 1)
            not_bit = ~bit
            for v in range(n):
                if planes[v] & bit:
                    child = planes[:]
                    cdirty = 0
                    for u in others[v]:
                        if child[u] & bit:
                            child[u] &= not_bit
                            cdirty |= 1 << u
                    r = search(child, processed, cdirty, prev_lt, prev_gt, cdirty)
                    if r is not None:
                        return r
            return None

        sol = search(planes, 0, (1 << n) - 1, [-1] * n, [-1] * n, (1 << n) - 1)
        digits = bytearray(n * n)
        inv_local = inv
        for v in range(n):
            a = sol[v]
            digit = v + 49
            while a:
                bit = a & -a
                digits[inv_local[bit.bit_length() - 1]] = digit
                a ^= bit
        buf = bytearray(b' ' * (2 * n * n))
        buf[::2] = digits
        for r in range(n):
            buf[2 * n * (r + 1) - 1] = 10
        out_parts.append(bytes(buf))
    out_name = name[:-3] + '.out' if name.endswith('.in') else name + '.out'
    with open(os.path.join(out_dir, out_name), 'wb') as f:
        f.write(b''.join(out_parts))
    os._exit(0)


main()
