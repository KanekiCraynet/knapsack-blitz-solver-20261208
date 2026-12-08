"""Hidden-regime tests: mirror competition.yaml hidden tests f01-f10,
plus crafted edges. Compares solver vs plain references (DP-by-weight
when W small, DP-by-value when sv small, brute force when n small)."""
import random
import sys

sys.path.insert(0, '/home/hatch/workspace/makefun/knapsack-20261208/solver')
import main as S
from test_diff import ref


def check(items, W, tag):
    filt = [(w, v) for (w, v) in items if w <= W and v > 0]
    got = S.solve_case(filt, W)
    want = ref(items, W)
    ok = got == want
    print(("PASS " if ok else "FAIL ") + tag + ("" if ok else f" got={got} want={want}"))
    return ok


random.seed(999)
fails = 0

# f01-style edges
edges = [
    ([], 0, "edge N=0 W=0"),
    ([], 5, "edge N=0 W>0"),
    ([(1, 5), (2, 6)], 0, "edge W=0 with items"),
    ([(5, 10), (9, 20)], 3, "edge all too heavy"),
    ([(8, 13), (9, 50)], 8, "edge exact fit"),
    ([(2, 0), (3, 0), (1, 0)], 6, "edge values 0"),
    ([(5, 50), (3, 27), (3, 27)], 6, "edge greedy-by-ratio loses"),
    ([(3, 4)], 9, "edge take-twice-would-win"),
    ([(10**12, 10**9), (999999999999, 999999999), (1, 0), (77, 5)], 10**18, "edge W=1e18 all fit"),
    ([(10**12, 3), (10**12, 2), (7*10**11, 2), (8*10**11, 1), (6*10**11, 1)], 25*10**11, "edge value-kind"),
    ([(1, 1)], 1, "edge single item fits"),
    ([(2, 1)], 1, "edge single item too heavy"),
    ([(1, 10**9)] * 20, 10, "edge equal items"),
    ([(10**12, 10**9)], 10**12, "edge max weight/value"),
]
for items, W, tag in edges:
    if not check(items, W, tag):
        fails += 1

# f02-style: 1500 small random (sample 60)
for t in range(60):
    n = random.randint(1, 12)
    W = random.randint(0, 60)
    items = [(random.randint(1, 40), random.randint(0, 100)) for _ in range(n)]
    if not check(items, W, f"f02-{t}"):
        fails += 1
        if fails > 5:
            break

# f03-style: 15000 items, all fit (sample 1, verify vs sum)
n = 15000
items = [(random.randint(1, 10**12), random.randint(0, 10**9)) for _ in range(n)]
W = sum(w for w, v in items)
got = S.solve_case([(w, v) for (w, v) in items if w <= W and v > 0], W)
want = sum(v for w, v in items)
print(("PASS " if got == want else "FAIL ") + f"f03-allfit-15k got={got} want={want}")
if got != want:
    fails += 1

# f04-style: N=20000, W=4000, only 250 usable
items = [(random.randint(1, 4000), random.randint(0, 10**9)) for _ in range(250)]
items += [(random.randint(4001, 10**12), random.randint(0, 10**9)) for _ in range(19750)]
random.shuffle(items)
if not check(items, 4000, "f04-20k-W4000"):
    fails += 1

# f06-style: MITM N=26,28,30 (brute ref only to n=22; use DP-value ref via sv)
for n in (26, 28, 30):
    items = [(random.randint(10**11, 10**12), random.randint(10**8, 10**9)) for _ in range(n)]
    W = int(sum(w for w, v in items) * random.uniform(0.4, 0.6))
    # reference: plain MITM (independent implementation, same algorithm family
    # but written separately) + DP-by-value is infeasible (sv huge); use
    # brute force on halves via itertools is 2^15, do a direct meet-in-middle
    # with a different enumeration (recursive) as cross-check
    filt = [(w, v) for (w, v) in items if w <= W and v > 0]
    got = S.solve_case(filt, W)
    # cross-check: DP by weight on capped W? W huge. Use recursive B&B exact.
    best = [0]
    order = sorted(filt, key=lambda p: -p[1] / p[0])
    suffix = [0] * (len(order) + 1)
    for i in range(len(order) - 1, -1, -1):
        suffix[i] = suffix[i + 1] + order[i][1]

    def bb(i, w, v):
        if v + suffix[i] <= best[0]:
            return
        if i == len(order):
            if v > best[0]:
                best[0] = v
            return
        wt, val = order[i]
        if w + wt <= W:
            bb(i + 1, w + wt, v + val)
        bb(i + 1, w, v)

    bb(0, 0, 0)
    ok = got == best[0]
    print(("PASS " if ok else "FAIL ") + f"f06-mitm-n{n} got={got} want={best[0]}")
    if not ok:
        fails += 1

# f07-style: N=150, W=8000, value = weight+800+-5
items = []
for _ in range(150):
    w = random.randint(1, 4000)
    v = w + 800 + random.randint(-5, 5)
    items.append((w, v))
if not check(items, 8000, "f07-N150-W8000"):
    fails += 1

# f08-style: N=20000, W=60 (ref via DP-by-weight, W small)
items = [(random.randint(1, 60), random.randint(0, 10**9)) for _ in range(20000)]
if not check(items, 60, "f08-20k-W60"):
    fails += 1

# f10-style: N=500, values 1-4, weights 1e9-1e12 (DP-by-value ref)
for t in range(2):
    items = [(random.randint(10**9, 10**12), random.randint(1, 4)) for _ in range(500)]
    W = int(sum(w for w, v in items) * 0.3)
    if not check(items, W, f"f10-N500-vsmall-{t}"):
        fails += 1

print("fails =", fails)
