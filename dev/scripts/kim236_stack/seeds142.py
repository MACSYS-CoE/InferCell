# KIM-236 item 4: summarise `tolerances.jl 142seeds` logs, to size 14.2 check 1b's
# slack on drift <= booked. For each log and arm: the excess (drift - booked) in
# particles, its largest value and where, its quantiles, how many replays pass the
# test's 1e-3 bound, and whether the excess grows with what was booked (rank
# correlation over the moieties that booked anything) or is a signed random leak.
#
#   python3 dev/scripts/kim236_stack/seeds142.py <log> [<log> ...]
import sys
from statistics import quantiles


def ranks(x):
    order = sorted(range(len(x)), key=lambda i: x[i])
    r = [0.0] * len(x)
    for k, i in enumerate(order):
        r[i] = float(k)
    return r


def spearman(x, y):
    rx, ry = ranks(x), ranks(y)
    n = len(x)
    mx, my = sum(rx) / n, sum(ry) / n
    cov = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    vx = sum((a - mx) ** 2 for a in rx) ** 0.5
    vy = sum((b - my) ** 2 for b in ry) ** 0.5
    return cov / (vx * vy)


for path in sys.argv[1:]:
    rows = []
    head = ""
    for line in open(path):
        if line.startswith("HEAD"):
            head = line.strip()
        f = line.rstrip("\n").split("\t")
        if len(f) == 8 and f[0] in ("partition", "mutation"):
            rows.append((f[0], int(f[1]), f[2], float(f[3]), float(f[4]),
                         float(f[5]), float(f[6]), int(f[7])))
    print(f"== {path}\n{head}")
    for arm in ("partition", "mutation"):
        a = [r for r in rows if r[0] == arm]
        if not a:
            continue
        reps = sorted({r[1] for r in a})
        worst = {}
        for r in a:
            if r[1] not in worst or r[5] > worst[r[1]][5]:
                worst[r[1]] = r
        w = [worst[k][5] for k in reps]
        top = max(a, key=lambda r: r[5])
        q = quantiles(w, n=20, method="inclusive") if len(w) > 1 else w * 19
        print(f"{arm}: {len(reps)} replays; per-replay max excess (particles): "
              f"median {q[9]:.3g}, 95th pct {q[18]:.3g}, max {top[5]:.4g} "
              f"(replay {top[1]}, {top[2]}, drift {top[3]:.6g}, booked {top[4]:.6g})")
        print(f"  replays over the test's 1e-3: {sum(x > 1e-3 for x in w)} of {len(w)}; "
              f"over 1e-2: {sum(x > 1e-2 for x in w)}")
        b = [r for r in a if r[4] > 0]
        if len(b) > 2:
            ratio = [r[5] / r[4] for r in b]
            print(f"  booked > 0: {len(b)} (replay, moiety) pairs; Spearman(excess, booked) "
                  f"= {spearman([r[5] for r in b], [r[4] for r in b]):.2f}; "
                  f"excess/booked from {min(ratio):.2g} to {max(ratio):.2g}")
        leaks = [r[6] for r in a]
        print(f"  signed end leak: {sum(x > 0 for x in leaks)} positive, "
              f"{sum(x < 0 for x in leaks)} negative; "
              f"largest |leak| {max(abs(x) for x in leaks):.3g}")
