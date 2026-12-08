"""Differential test: solver vs plain references, across regimes."""
import random
import sys
from itertools import combinations

sys.path.insert(0, '/home/hatch/workspace/makefun/knapsack-20261208/solver')
import main as S


def ref_weight(items, W):
    dp = [0] * (W + 1)
    for wt, val in items:
        for w in range(W, wt - 1, -1):
            nv = dp[w - wt] + val
            if nv > dp[w]:
                dp[w] = nv
    return dp[W]


def ref_value(items, W):
    sv = sum(v for _, v in items)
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


def ref_brute(items, W):
    best = 0
    n = len(items)
    for r in range(n + 1):
        for combo in combinations(range(n), r):
            w = sum(items[i][0] for i in combo)
            if w <= W:
                v = sum(items[i][1] for i in combo)
                if v > best:
                    best = v
    return best


def ref(items, W):
    items = [(w, v) for (w, v) in items if w <= W and v > 0]
    if not items:
        return 0
    sv = sum(v for _, v in items)
    if W <= 200000:
        return ref_weight(items, W)
    if sv <= 200000:
        return ref_value(items, W)
    if len(items) <= 22:
        return ref_brute(items, W)
    raise ValueError("no reference for this regime")


def run_case(items, W, tag):
    filt = [(w, v) for (w, v) in items if w <= W and v > 0]
    got = S.solve_case(filt, W)
    want = ref(items, W)
    if got != want:
        print(f"FAIL {tag}: W={W} n={len(items)} got={got} want={want}")
        print("  items:", items[:12])
        return False
    return True


random.seed(12345)
fails = 0
total = 0

for t in range(60):  # DP-by-weight (small W)
    n = random.randint(1, 30)
    W = random.randint(0, 200)
    items = [(random.randint(1, 200), random.randint(0, 1000)) for _ in range(n)]
    total += 1
    if not run_case(items, W, f"dpw-{t}"):
        fails += 1
        if fails > 5:
            break

for t in range(60):  # DP-by-value (small values, huge W)
    n = random.randint(1, 40)
    W = random.randint(10**9, 10**12)
    items = [(random.randint(10**8, 10**12), random.randint(0, 10)) for _ in range(n)]
    total += 1
    if not run_case(items, W, f"dpv-{t}"):
        fails += 1
        if fails > 5:
            break

for t in range(30):  # MITM (n<=22 for brute ref, huge W and values)
    n = random.randint(12, 22)
    W = random.randint(10**11, 10**12)
    items = [(random.randint(10**10, 10**12), random.randint(10**7, 10**9)) for _ in range(n)]
    total += 1
    if not run_case(items, W, f"mitm-{t}"):
        fails += 1
        if fails > 5:
            break

for t in range(20):  # all fit
    n = random.randint(1, 50)
    items = [(random.randint(1, 100), random.randint(0, 1000)) for _ in range(n)]
    W = sum(w for w, v in items) + random.randint(0, 100)
    total += 1
    if not run_case(items, W, f"allfit-{t}"):
        fails += 1
        if fails > 5:
            break

for t in range(20):  # p1-like (N 80-120, W 500-800, values up to 1e6)
    n = random.randint(80, 120)
    W = random.randint(500, 800)
    items = [(random.randint(1, W // 2), random.randint(0, 10**6)) for _ in range(n)]
    total += 1
    if not run_case(items, W, f"p1-{t}"):
        fails += 1
        if fails > 5:
            break

print(f"total={total} fails={fails}")
