"""Keep the smallest certified packing per n across several submissions, then reuse good
packings at other sizes (drop squares, or add an L-shaped border: side + 1).
Usage: python3 merge.py OUT.csv IN1.csv IN2.csv ..."""
import csv, math, sys
from collections import defaultdict
from multiprocessing import Pool
from validate import check

GAP = 1e-10  # spacing used for border squares


def border(rows):
    """Add an L-shaped layer of grid squares along the top and right of a packing."""
    pts = [(float(x), float(y), float(a)) for _, x, y, a in rows]
    half = [(abs(math.cos(a)) + abs(math.sin(a))) / 2 for _, _, a in pts]
    x0 = min(p[0] - h for p, h in zip(pts, half))
    y0 = min(p[1] - h for p, h in zip(pts, half))
    L = max(max(p[0] + h for p, h in zip(pts, half)) - x0, max(p[1] + h for p, h in zip(pts, half)) - y0)
    k = int(L + 1e-6)
    side, step = L + GAP + 0.5, 1 + GAP
    new = [(p[0] - x0, p[1] - y0, p[2]) for p in pts]
    new += [(0.5 + i * step, side, 0) for i in range(k)] + [(side, 0.5 + i * step, 0) for i in range(k)]
    return new + [(side, side, 0)]

if __name__ == "__main__":
    best = {}
    for path in sys.argv[2:]:
        raw = defaultdict(list)
        with open(path) as f:
            for r in csv.DictReader(f):
                raw[int(r["n"])].append((r["square_id"], r["x"], r["y"], r["angle"]))
        jobs = [(n, [(int(a), float(b), float(c), float(d)) for a, b, c, d in v]) for n, v in raw.items()]
        with Pool() as pool:
            for n, L, _ in pool.imap_unordered(check, jobs, 8):
                if L is not None and (n not in best or L < best[n][0]):
                    best[n] = (L, raw[n])
    for n in range(1, 1001):  # borders, smallest n first so that they chain
        L, rows = best[n]
        m = n + 2 * int(L + 1e-6) + 1
        while m > n and m <= 1000 and best[m][0] > L + 1 + 1e-7:
            cand = border(rows)[-m:]  # extra squares (if any) are dropped from the old packing
            _, side, _ = check((m, [(i, *p) for i, p in enumerate(cand)]))
            if side is None or side > best[m][0] - 1e-9:
                break
            best[m] = (side, [(str(i), *map(repr, map(float, p))) for i, p in enumerate(cand)])
            m -= 1
    for n in range(999, 0, -1):  # fewer squares never need a larger box
        if best[n + 1][0] < best[n][0]:
            rows = best[n + 1][1][:n]
            best[n] = check((n, [(i, *map(float, r[1:])) for i, r in enumerate(rows)]))[1], [(str(i), *r[1:]) for i, r in enumerate(rows)]
    with open(sys.argv[1], "w") as f:
        f.write("id,n,square_id,x,y,angle\n")
        k = 0
        for n in sorted(best):
            for row in best[n][1]:
                f.write(f"{k},{n},{','.join(row)}\n")
                k += 1
