"""Independent check of a submission: certifies no overlaps, then scores it.

Every pair must be separated by MARGIN, far above double rounding error (~1e-14),
so a pass here implies a pass under Kaggle's exact interval check.
Usage: python3 validate.py submission.csv
"""
import csv, math, sys
from collections import defaultdict
from multiprocessing import Pool

MARGIN = 1e-12


def check(item):
    n, rows = item
    ids = sorted(r[0] for r in rows)
    if ids != list(range(n)):
        return n, None, "bad square ids"
    geo, cells = [], defaultdict(list)
    for i, (_, x, y, a) in enumerate(rows):
        c, s = math.cos(a), math.sin(a)
        geo.append((x, y, c, s, (abs(c) + abs(s)) / 2))
        cells[int(x // 1.5), int(y // 1.5)].append(i)
    for (cx, cy), members in cells.items():
        near = [j for dx in (-1, 0, 1) for dy in (-1, 0, 1) for j in cells.get((cx + dx, cy + dy), ())]
        for i in members:
            x, y, c, s, _ = geo[i]
            for j in near:
                if j <= i:
                    continue
                X, Y, C, S, _ = geo[j]
                dx, dy = X - x, Y - y
                # separating axis test: the half-extent of each square on the other's axes
                r = 0.5 + (abs(c * C + s * S) + abs(c * S - s * C)) / 2
                gap = max(abs(dx * c + dy * s), abs(dy * c - dx * s),
                          abs(dx * C + dy * S), abs(dy * C - dx * S)) - r
                if gap < MARGIN:
                    return n, None, f"squares {i},{j} gap {gap:.3g}"
    w = max(g[0] + g[4] for g in geo) - min(g[0] - g[4] for g in geo)
    h = max(g[1] + g[4] for g in geo) - min(g[1] - g[4] for g in geo)
    return n, max(w, h), ""


if __name__ == "__main__":
    puzzles = defaultdict(list)
    with open(sys.argv[1]) as f:
        for k, r in enumerate(csv.DictReader(f)):
            assert int(r["id"]) == k, "ids must run 0,1,2,..."
            puzzles[int(r["n"])].append((int(r["square_id"]), float(r["x"]), float(r["y"]), float(r["angle"])))
    total, bad = 0.0, 0
    with Pool() as pool:
        res = {n: (L, msg) for n, L, msg in pool.imap_unordered(check, puzzles.items(), 8)}
    for n in range(1, 1001):
        L, msg = res.get(n, (None, "missing"))
        if L is None:
            bad += 1
            print(f"INVALID n={n}: {msg}")
            L = math.ceil(math.sqrt(n))
        total += L / math.sqrt(n) - 1
    print(f"puzzles {len(res)}, invalid {bad}, score {total:.10f}")
    if len(sys.argv) > 2:  # optionally dump the side achieved for every n
        with open(sys.argv[2], "w") as f:
            f.writelines(f"{n},{res[n][0]}\n" for n in sorted(res))
