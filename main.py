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

K7: Lagrangian core reduction — the greedy/Dantzig bound fixes items
far from the break ratio (exact integer arithmetic), and only the
small core near the break item is solved exactly (MITM/DP dispatch).
"""
import heapq
import os
import sys
from bisect import bisect_right

LIM = 2000000
PLAIN_CELLS = 5000  # below this, textbook loops beat SWAR setup cost
CORE_MIN_N = 30  # K7: below this the sort + bound passes cost more than the DP they save
BNB_NODE_CAP = 10000  # K7 B&B: abort to MITM past this many nodes (bounds worst-case time)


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
    """max value, dp[w] = best value with weight at most w. SWAR-packed.
    Adaptive limb width: B = bit_length(sv)+1 (min 2) — values never
    exceed sv, so the guard bit stays empty and no inter-limb carry
    corrupts a limb (D[l-wt] + val <= 2*sv < 2**B)."""
    B = max(sv.bit_length() + 1, 2)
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
        # Branchless select via XOR (3 big-int ops vs 4): S=1 -> cand.
        D = (D ^ ((D ^ cand) & S)) & FULL
    return (D >> (B * W)) & ((1 << B) - 1)


def dp_value(items, W, sv):
    """min weight, dp[v] = least weight for value exactly v. SWAR-packed.
    Adaptive limb width: B = bit_length(2*W)+2 (min 2), INF = 1<<(B-2).
    Weights never exceed W and INF + wt < 2**(B-1), so the guard bit
    stays empty and no inter-limb carry corrupts a limb."""
    B = max((2 * W).bit_length() + 2, 2)
    INF = 1 << (B - 2)
    M = ((1 << (B * (sv + 1))) - 1) // ((1 << B) - 1)
    HI = M << (B - 1)
    FULL = (1 << (B * (sv + 1))) - 1
    D = INF * M - INF  # limb 0 = 0, rest INF
    cache = {}
    inflow = {}
    for wt, val in items:
        mv = cache.get(val)
        if mv is None:
            mv = M & ~((1 << (B * val)) - 1)
            cache[val] = mv
            # INF in the low val limbs: candidate is "no candidate" there,
            # and a 0 would wrongly win the min
            inflow[val] = INF * (M & ((1 << (B * val)) - 1))
        cand = (D << (B * val)) + wt * mv
        cand |= inflow[val]
        diff = D - cand
        S = diff & HI
        # K1 sign-spread (see dp_weight): 3 big-int ops replace the
        # 6-step OR-propagation; no cross-limb borrow by construction.
        S |= S - (S >> (B - 1))
        # Branchless select via XOR (reversed polarity, S=1 -> D):
        # cand ^ ((D ^ cand) & S).
        D = (cand ^ ((D ^ cand) & S)) & FULL
    # highest v with dp[v] <= W: sign bits of D - W*M, top set bit
    E = D - W * M
    S2 = E & HI
    if not S2:
        return 0
    return (S2.bit_length() - 1 - (B - 1)) // B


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


def _core_reduce(items, W):
    """K7: Lagrangian core reduction (exact).

    Sort by efficiency; greedy feasible LB (take in order if it fits,
    plus the best single item); the break item b (first that does not
    fit) gives the Lagrangian multiplier lambda = v_b / w_b. Exact
    integer reduced costs U_i = v_i*w_b - v_b*w_i (sign = sign of
    v_i - lambda*w_i). With S = sum of positive U_i, the scaled
    Lagrangian bound is vb*W + S (= wb * L(lambda)) and the scaled
    incumbent is lb*wb. An item with U_i > 0 is fixed IN when the best
    solution without it (bound scaled_L - U_i) cannot beat the
    incumbent; an item with U_i < 0 is fixed OUT when the best solution
    with it (bound scaled_L + U_i) cannot beat the incumbent. Both
    bounds are valid upper bounds for every lambda >= 0, so the fixing
    is exact: the optimum is max(fixed value + core optimum, LB).
    Items near the break ratio (U_i ~ 0) stay in the core. Measured
    cores: p1 ~24/101, f04 41/246, f08 1/261, f07 49/150,
    f10 ~260/500, f06 ~24/30. Returns (core, fixed_value,
    remaining_W, lb). If every item fits, core is [] and fixed_value
    is the total value."""
    s = sorted(items, key=lambda p: p[1] / p[0], reverse=True)
    cap = W
    lb = 0
    best_single = 0
    b = -1
    for i, (w, v) in enumerate(s):
        # best single item: only items that fit the full capacity are
        # feasible on their own (an item heavier than W2 but lighter
        # than W must NOT count — it cannot be taken at all here)
        if w <= W and v > best_single:
            best_single = v
        if w <= cap:
            cap -= w
            lb += v
        elif b < 0:
            b = i
    if lb < best_single:
        lb = best_single
    if b < 0:
        return [], lb, W, lb
    wb, vb = s[b]
    Us = []
    S = 0
    for w, v in s:
        u = v * wb - vb * w
        Us.append(u)
        if u > 0:
            S += u
    scaled_L = vb * W + S
    scaled_LB = lb * wb
    core = []
    fw = 0
    fv = 0
    for (w, v), u in zip(s, Us):
        if u > 0 and scaled_L - u <= scaled_LB:
            fw += w
            fv += v
        elif u < 0 and scaled_L + u <= scaled_LB:
            pass  # fixed OUT
        else:
            core.append((w, v))
    return core, fv, W - fw, lb


def _greedy_lb(items, W):
    """Feasible lower bound for B&B: greedy by efficiency + best single
    item that fits (the best-single must fit W, else it is not a
    feasible incumbent and B&B would return an inflated value)."""
    s = sorted(items, key=lambda p: p[1] / p[0], reverse=True)
    cap = W
    lb = 0
    best_single = 0
    for w, v in s:
        if w <= W and v > best_single:
            best_single = v
        if w <= cap:
            cap -= w
            lb += v
    return lb if lb >= best_single else best_single


def _bnb(items, W, incumbent, node_cap=BNB_NODE_CAP):
    """K7 branch-and-bound, exact integer Dantzig bound, items taken in
    efficiency order (take branch first). Returns the optimum, or None
    when node_cap is hit (caller falls back to MITM). Items are sorted
    here, so callers may pass any order. Validated: matches MITM /
    brute force on f06-like and p1-core cases (see knapsack-k7 report).
    """
    s = sorted(items, key=lambda p: p[1] / p[0], reverse=True)
    n = len(s)
    pw = [0] * (n + 1)
    pv = [0] * (n + 1)
    for i, (w, v) in enumerate(s):
        pw[i + 1] = pw[i] + w
        pv[i + 1] = pv[i] + v
    best = incumbent
    nodes = 0
    stack = [(0, W, 0)]
    while stack:
        i, cap, cur = stack.pop()
        nodes += 1
        if nodes > node_cap:
            return None
        if i == n:
            if cur > best:
                best = cur
            continue
        # last whole item j: items[i..j] fit in cap, item j+1 is fractional
        lo = bisect_right(pw, pw[i] + cap, i + 1, n + 1) - 1
        j = lo - 1
        if j >= n - 1:
            # everything left fits: exact optimum from this node
            bound_num = cur + (pv[n] - pv[i])
            if bound_num > best:
                best = bound_num
            continue
        whole_v = pv[j + 1] - pv[i]
        whole_w = pw[j + 1] - pw[i]
        wj, vj = s[j + 1]
        # Dantzig bound, exact integer compare (no floats):
        # prune when cur + whole_v + (cap - whole_w)*vj/wj <= best
        if (cur + whole_v) * wj + (cap - whole_w) * vj <= best * wj:
            continue
        w0, v0 = s[i]
        stack.append((i + 1, cap, cur))
        if w0 <= cap:
            stack.append((i + 1, cap - w0, cur + v0))
    return best


def _dispatch(items, W):
    """Pick the exact method by the case's bounds (was inline in
    solve_case). Recomputes n/sv on the given (possibly reduced) set."""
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
        # K7: B&B with Dantzig bound beats MITM 3.8-8.8x on f06-like
        # cases; node cap falls back to MITM on pathological inputs.
        r = _bnb(items, W, _greedy_lb(items, W))
        if r is not None:
            return r
        return mitm(items, W)
    return dp_weight(items, W, sv) if W <= sv else dp_value(items, W, sv)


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
    # K7 Lagrangian core reduction (exact); gated to n >= 30 so the
    # sort + bound passes never cost more than the DP they save
    # (f02-like n<=12 plain loops are ~12 us/case).
    if n >= CORE_MIN_N:
        core, fv, W2, lb = _core_reduce(items, W)
        if len(core) < n:
            return max(fv + _dispatch(core, W2), lb)
    return _dispatch(items, W)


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
