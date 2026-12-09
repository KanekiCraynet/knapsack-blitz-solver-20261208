"""0/1 Knapsack Blitz - exact solver (Python 3.13, stdlib only).
Reads /input/<id>.in, writes /output/<id>.out. K1 SWAR DP + K2 multiplicity
reduction + K3 Pareto MITM + K7 Lagrangian core reduction & B&B + stack
layers L2/L3/L4/L5/L6/L9/L10/L11. Repair 9 Des 2026: comments/docstrings
stripped (the __main__ script is compiled from source on EVERY fresh run,
so source size is a real per-run cost); logic identical to the stack copy.
"""
import heapq
import os
import sys
from bisect import bisect_right
from operator import itemgetter

LIM = 2000000
PLAIN_CELLS = 5000
CORE_MIN_N = 30
BNB_NODE_CAP = 10000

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
    if sv < 32768:
        B = 16
    elif sv < 2147483648:
        B = 32
    elif sv < 140737488355328:
        B = 48
    else:
        B = 64
    M = ((1 << (B * (W + 1))) - 1) // ((1 << B) - 1)
    HI = M << (B - 1)
    FULL = (1 << (B * (W + 1))) - 1
    D = 0
    cache = {}
    for wt, val in items:
        if wt > W:
            continue
        mw = cache.get(wt)
        if mw is None:
            mw = M & ~((1 << (B * wt)) - 1)
            cache[wt] = mw
        cand = (D << (B * wt)) + val * mw
        diff = D - cand
        S = diff & HI
        S |= S - (S >> (B - 1))
        D = ((D & ~S) | (cand & S)) & FULL
    return (D >> (B * W)) & ((1 << B) - 1)

def dp_value(items, W, sv):
    B = 64
    INF = 1 << 62
    M = ((1 << (64 * (sv + 1))) - 1) // ((1 << 64) - 1)
    HI = M << 63
    FULL = (1 << (64 * (sv + 1))) - 1
    D = INF * M - INF
    cache = {}
    inflow = {}
    for wt, val in items:
        mv = cache.get(val)
        if mv is None:
            mv = M & ~((1 << (64 * val)) - 1)
            cache[val] = mv
            inflow[val] = INF * (M & ((1 << (64 * val)) - 1))
        cand = (D << (64 * val)) + wt * mv
        cand |= inflow[val]
        diff = D - cand
        S = diff & HI
        S |= S - (S >> 63)
        D = ((D & S) | (cand & ~S)) & FULL
    E = D - W * M
    S2 = E & HI
    if not S2:
        return 0
    return (S2.bit_length() - 1 - 63) // 64

def _pareto(pairs):
    pairs.sort(key=lambda p: (p[0], -p[1]))
    out = []
    best = -1
    for w, v in pairs:
        if v > best:
            best = v
            out.append((w, v))
    return out

def mitm(items, W):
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
    if W <= 256:
        groups = [[] for _ in range(W + 1)]
        for wt, val in items:
            groups[wt].append(val)
        out = []
        for wt, vals in enumerate(groups):
            if not vals:
                continue
            keep = W // wt
            if len(vals) > keep:
                vals = heapq.nlargest(keep, vals)
            out.extend((wt, v) for v in vals)
        return out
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
    s = sorted(items, key=lambda p: p[1] / p[0], reverse=True)
    cap = W
    lb = 0
    best_single = 0
    b = -1
    for i, (w, v) in enumerate(s):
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
        return [], lb, W, lb, 0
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
    core_sv = 0
    fw = 0
    fv = 0
    for (w, v), u in zip(s, Us):
        if u > 0 and scaled_L - u <= scaled_LB:
            fw += w
            fv += v
        elif u < 0 and scaled_L + u <= scaled_LB:
            pass
        else:
            core.append((w, v))
            core_sv += v
    return core, fv, W - fw, lb, core_sv

def _greedy_lb(items, W):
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
        lo = bisect_right(pw, pw[i] + cap, i + 1, n + 1) - 1
        j = lo - 1
        if j >= n - 1:
            bound_num = cur + (pv[n] - pv[i])
            if bound_num > best:
                best = bound_num
            continue
        whole_v = pv[j + 1] - pv[i]
        whole_w = pw[j + 1] - pw[i]
        wj, vj = s[j + 1]
        if (cur + whole_v) * wj + (cap - whole_w) * vj <= best * wj:
            continue
        w0, v0 = s[i]
        stack.append((i + 1, cap, cur))
        if w0 <= cap:
            stack.append((i + 1, cap - w0, cur + v0))
    return best

def _dispatch(items, W, sv=None):
    n = len(items)
    if n == 0:
        return 0
    if sv is None:
        sv = 0
        for _, v in items:
            sv += v
    nw = n * W
    nv = n * sv
    if n <= 30 and W >= 150 and nw <= LIM:
        r = _bnb(items, W, _greedy_lb(items, W), node_cap=2000)
        if r is not None:
            return r
    if nw <= LIM and (nv > LIM or W <= sv):
        return dp_weight_plain(items, W) if nw <= PLAIN_CELLS else dp_weight(items, W, sv)
    if nv <= LIM:
        if nv > PLAIN_CELLS and nw <= LIM:
            bw = 16 if sv < 32768 else 32 if sv < 2147483648 else 48 if sv < 140737488355328 else 64
            if bw * (W + 1) < 64 * (sv + 1):
                return dp_weight(items, W, sv)
        return dp_value_plain(items, W, sv) if nv <= PLAIN_CELLS else dp_value(items, W, sv)
    if nw <= LIM:
        return dp_weight_plain(items, W) if nw <= PLAIN_CELLS else dp_weight(items, W, sv)
    if n <= 30:
        r = _bnb(items, W, _greedy_lb(items, W))
        if r is not None:
            return r
        return mitm(items, W)
    bw = 16 if sv < 32768 else 32 if sv < 2147483648 else 48 if sv < 140737488355328 else 64
    return dp_weight(items, W, sv) if bw * (W + 1) <= 64 * (sv + 1) else dp_value(items, W, sv)

def solve_case(items, W):
    n = len(items)
    if n == 0:
        return 0
    if n >= 64:
        sw = sum(map(itemgetter(0), items))
        sv = sum(map(itemgetter(1), items))
    else:
        sw = 0
        sv = 0
        for w, v in items:
            sw += w
            sv += v
    if sw <= W:
        return sv
    if n >= 64:
        items = reduce_multiplicity(items, W)
        n = len(items)
        if n == 0:
            return 0
        sv = sum(map(itemgetter(1), items))
    if n >= CORE_MIN_N:
        core, fv, W2, lb, core_sv = _core_reduce(items, W)
        if len(core) < n:
            return max(fv + _dispatch(core, W2, core_sv), lb)
    return _dispatch(items, W, sv)

def main():
    if len(sys.argv) >= 3:
        inp, outp = sys.argv[1], sys.argv[2]
    else:
        d = os.listdir('/input')
        name = d[0]
        inp = '/input/' + name
        outp = '/output/' + (name[:-3] + '.out' if name.endswith('.in') else name + '.out')
    data = open(inp, 'rb').read()
    if len(data) < 150000:
        nums = list(map(int, data.split()))
        p = 0
        T = nums[p]
        p += 1
        out = []
        for _ in range(T):
            N = nums[p]
            W = nums[p + 1]
            p += 2
            if N >= 32:
                items = [(w, v) for w, v in zip(nums[p:p + 2 * N:2],
                                                nums[p + 1:p + 2 * N:2])
                         if w <= W and v > 0]
            else:
                items = [(nums[i], nums[i + 1])
                         for i in range(p, p + 2 * N, 2)
                         if nums[i] <= W and nums[i + 1] > 0]
            p += 2 * N
            out.append(str(solve_case(items, W)))
        open(outp, 'w').write('\n'.join(out) + '\n')
        return
    toks = data.split()
    p = 0
    T = int(toks[p])
    p += 1
    out = []
    for _ in range(T):
        N = int(toks[p])
        W = int(toks[p + 1])
        p += 2
        use_bytes = False
        if N >= 500:
            Wb = toks[p - 1]
            lw = len(Wb)
            dropped = 0
            ok = True
            for i in range(p, p + 64, 2):
                wt = toks[i]
                if not wt.isdigit():
                    ok = False
                    break
                if len(wt) > lw or (len(wt) == lw and wt > Wb):
                    dropped += 1
            use_bytes = ok and dropped >= 8
        if use_bytes:
            Wb = toks[p - 1]
            lw = len(Wb)
            items = []
            for i in range(p, p + 2 * N, 2):
                wt = toks[i]
                if len(wt) > lw or (len(wt) == lw and wt > Wb):
                    continue
                v = int(toks[i + 1])
                if v > 0:
                    items.append((int(wt), v))
        else:
            nums = list(map(int, toks[p:p + 2 * N]))
            if N >= 32:
                items = [(w, v) for w, v in zip(nums[0:2 * N:2],
                                                nums[1:2 * N:2])
                         if w <= W and v > 0]
            else:
                items = [(nums[i], nums[i + 1])
                         for i in range(0, 2 * N, 2)
                         if nums[i] <= W and nums[i + 1] > 0]
        p += 2 * N
        out.append(str(solve_case(items, W)))
    open(outp, 'w').write('\n'.join(out) + '\n')

if __name__ == '__main__':
    main()
