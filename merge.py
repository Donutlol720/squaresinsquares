"""Keep the smallest certified packing per n across several submissions.
Usage: python3 merge.py OUT.csv IN1.csv IN2.csv ..."""
import csv, sys
from collections import defaultdict
from multiprocessing import Pool
from validate import check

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
    with open(sys.argv[1], "w") as f:
        f.write("id,n,square_id,x,y,angle\n")
        k = 0
        for n in sorted(best):
            for row in best[n][1]:
                f.write(f"{k},{n},{','.join(row)}\n")
                k += 1
