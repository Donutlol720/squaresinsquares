"""Merge core files, keeping the best f per (a, b, gain) and dropping dominated cores.
Usage: python3 corelib.py OUT.txt IN1.txt IN2.txt ..."""
import sys

best = {}
for path in sys.argv[2:]:
    with open(path) as f:
        for head in f:
            if head[0] != "C":
                continue
            _, a, b, g, v = head.split()
            key, v, body = (int(a), int(b), int(g)), float(v), next(f)
            if key not in best or v < best[key][0]:
                best[key] = (v, head, body)
with open(sys.argv[1], "w") as out:
    for (a, b, g), (v, head, body) in best.items():
        smaller = ((a - 1, b, g), (a, b - 1, g), (a, b, g + 1))
        if not any(k in best and best[k][0] <= v + 1e-9 for k in smaller):
            out.write(head + body)
