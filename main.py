"""0/1 Knapsack Blitz — exact solver (Python 3.13, stdlib only).

Reads /input/<id>.in, writes /output/<id>.out (argv[1]/argv[2] override
for local testing). Dispatch per case over the four bounds the rules
guarantee: all-fit sum, meet-in-the-middle (n<=30), SWAR-packed DP by
weight (n*W<=2M), SWAR-packed DP by value (n*sum(v)<=2M).

SWAR: many DP cells packed into one Python int (one 32/64-bit limb per
cell); one big-int op processes all cells at once (C speed). The
per-limb max/min uses the borrow-sign trick: in D-cand the top bit of
a limb is set iff that limb of D is smaller (a borrow out of an equal
limb is harmless — the limbs are equal there, so either side wins).
"""
import heapq
import os
import sys
from bisect import bisect_right

LIM = 2000000
PLAIN_CELLS = 5000  # below this, textbook loops beat SWAR setup cost


def dp_weight_plain(items, W):
    dp = [0] * (W + 1)
    for wt, val in items:
        for w in range(W, wt - 1, -1):
            nv = dp[w - wt] + val
            if nv > dp[w]:
                dp[w] = nv
    return dp[W]


def dp_value_plain(items, W, sv):
    INF = float('inf')
    dp = [INF] * (sv + 1)
    dp[0] = 0
    for wt, val in items:
        for v in range(sv, val - 1, -1):
            nw = dp[v - val] + wt
            if nw < dp[v]:
                dp[v] = nw
    best = 0
    for v in range(sv + 1):
        if dp[v] <= W:
            best = v
    return best


def dp_weight(items, W, sv):
    """max value, dp[w] = best value with weight at most w. SWAR-packed."""
    B = 32 if sv < 2147483648 else 64
    M = ((1 << (B * (W + 1))) - 1) // ((1 << B) - 1)
    HI = M << (B - 1)
    FULL = (1 << (B * (W + 1))) - 1
    D = 0
    cache = {}
    for wt, val in items:
        mw = cache.get(wt)
        if mw is None:
            mw = M & ~((1 << (B * wt)) - 1)
            cache[wt] = mw
        cand = (D << (B * wt)) + val * mw
        diff = D - cand
        S = diff & HI
        # K1 sign-spread: S holds only each limb's top bit; S >> (B-1)
        # moves it to bit 0, and the subtract fills bits 0..B-2 with no
        # cross-limb borrow (minuend limb is 2^(B-1) iff subtrahend is 1).
        S |= S - (S >> (B - 1))
        D = ((D & ~S) | (cand & S)) & FULL
    return (D >> (B * W)) & ((1 << B) - 1)


def dp_value(items, W, sv):
    """min weight, dp[v] = least weight for value exactly v. SWAR-packed."""
    B = 64
    INF = 1 << 62
    M = ((1 << (64 * (sv + 1))) - 1) // ((1 << 64) - 1)
    HI = M << 63
    FULL = (1 << (64 * (sv + 1))) - 1
    D = INF * M - INF  # limb 0 = 0, rest INF
    cache = {}
    inflow = {}
    for wt, val in items:
        mv = cache.get(val)
        if mv is None:
            mv = M & ~((1 << (64 * val)) - 1)
            cache[val] = mv
            # INF in the low val limbs: candidate is "no candidate" there,
            # and a 0 would wrongly win the min
            inflow[val] = INF * (M & ((1 << (64 * val)) - 1))
        cand = (D << (64 * val)) + wt * mv
        cand |= inflow[val]
        diff = D - cand
        S = diff & HI
        # K1 sign-spread (see dp_weight): 3 big-int ops replace the
        # 6-step OR-propagation; no cross-limb borrow by construction.
        S |= S - (S >> 63)
        D = ((D & S) | (cand & ~S)) & FULL
    # highest v with dp[v] <= W: sign bits of D - W*M, top set bit
    E = D - W * M
    S2 = E & HI
    if not S2:
        return 0
    return (S2.bit_length() - 1 - 63) // 64


def _pareto(pairs):
    """Keep only non-dominated (w, v) pairs, sorted by w with strictly
    increasing v. Exact: a dominated partial pair can never lead to a
    better completion (any completion feasible from it is feasible from
    its dominator with value >=). For equal w only the max v survives
    (sort puts it first, the rest fail the strictly-increasing test)."""
    pairs.sort(key=lambda p: (p[0], -p[1]))
    out = []
    best = -1
    for w, v in pairs:
        if v > best:
            best = v
            out.append((w, v))
    return out


def mitm(items, W):
    """meet in the middle, n <= 30. K3: prune each half to its Pareto
    frontier DURING generation (was: full 2^(n/2) lists, only the second
    half filtered after a full sort; the first half was never filtered).
    Measured frontier on f06-like: 33-80 pairs vs 8k-33k raw."""
    n = len(items)
    n1 = n // 2
    A = items[:n1]
    B = items[n1:]
    sa = [(0, 0)]
    for wt, val in A:
        sa = _pareto(sa + [(w + wt, v + val) for (w, v) in sa if w + wt <= W])
    sb = [(0, 0)]
    for wt, val in B:
        sb = _pareto(sb + [(w + wt, v + val) for (w, v) in sb if w + wt <= W])
    bw = [w for w, _ in sb]
    bv = [v for _, v in sb]
    ans = 0
    for w, v in sa:
        i = bisect_right(bw, W - w) - 1
        if i >= 0:
            t = v + bv[i]
            if t > ans:
                ans = t
    return ans


def reduce_multiplicity(items, W):
    """K2: drop items that cannot be in an optimal solution. For each
    weight w, at most W//w items of that weight can fit, so keep only
    the highest-valued ones (exact dominance, Martello-Toth). Measured:
    f08-like 20,000 -> 261 items, grouping cost ~2.8 ms; f04-like
    250 -> 246 (near no-op); 40 items ~33 us. Returns a new list."""
    groups = {}
    for wt, val in items:
        g = groups.get(wt)
        if g is None:
            groups[wt] = [val]
        else:
            g.append(val)
    out = []
    for wt, vals in groups.items():
        keep = W // wt
        if len(vals) > keep:
            vals = heapq.nlargest(keep, vals)
        out.extend((wt, v) for v in vals)
    return out


def solve_case(items, W):
    n = len(items)
    if n == 0:
        return 0
    sw = 0
    sv = 0
    for w, v in items:
        sw += w
        sv += v
    if sw <= W:
        return sv
    # K2 multiplicity reduction (exact) before dispatch; recompute n/sv
    # on the reduced set (bounds only shrink, dispatch stays safe).
    # Gated to n >= 64: below that the dict-grouping pass costs more
    # than any plausible saving (f02-like n<=12 regressed +21% ungated).
    if n >= 64:
        items = reduce_multiplicity(items, W)
        n = len(items)
        if n == 0:
            return 0
        sv = 0
        for _, v in items:
            sv += v
    nw = n * W
    nv = n * sv
    if nw <= LIM and (nv > LIM or W <= sv):
        return dp_weight_plain(items, W) if nw <= PLAIN_CELLS else dp_weight(items, W, sv)
    if nv <= LIM:
        return dp_value_plain(items, W, sv) if nv <= PLAIN_CELLS else dp_value(items, W, sv)
    if nw <= LIM:
        return dp_weight_plain(items, W) if nw <= PLAIN_CELLS else dp_weight(items, W, sv)
    if n <= 30:
        return mitm(items, W)
    return dp_weight(items, W, sv) if W <= sv else dp_value(items, W, sv)


def main():
    if len(sys.argv) >= 3:
        inp, outp = sys.argv[1], sys.argv[2]
    else:
        d = os.listdir('/input')
        name = d[0]
        inp = '/input/' + name
        outp = '/output/' + (name[:-3] + '.out' if name.endswith('.in') else name + '.out')
    data = open(inp, 'rb').read()
    nums = list(map(int, data.split()))
    p = 0
    T = nums[p]
    p += 1
    out = []
    for _ in range(T):
        N = nums[p]
        W = nums[p + 1]
        p += 2
        # list comprehension (faster than an append loop) over the flat pairs
        items = [(nums[i], nums[i + 1]) for i in range(p, p + 2 * N, 2)
                 if nums[i] <= W and nums[i + 1] > 0]
        p += 2 * N
        out.append(str(solve_case(items, W)))
    open(outp, 'w').write('\n'.join(out) + '\n')


if __name__ == '__main__':
    main()
