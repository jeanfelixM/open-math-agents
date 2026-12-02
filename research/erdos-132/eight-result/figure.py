"""Verify and draw a 4 by 4 grid with the two left corners removed."""
from collections import Counter
from itertools import combinations, product
from pathlib import Path
from math import sqrt

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle


points = set(product(range(4), repeat=2)) - {(0, 0), (0, 3)}
circle = {p for p in points if sum((2*x - 3)**2 for x in p) == 10}
counts = Counter((x-u)**2 + (y-v)**2 for (x,y),(u,v) in combinations(points, 2))
assert len(points) == 14 and len(circle) == 8
assert sorted(counts.items()) == [(1,20),(2,16),(4,12),(5,20),(8,6),(9,5),(10,8),(13,4)]

fig, ax = plt.subplots(figsize=(4.5, 4), layout="constrained")
for i in range(4):
    ax.plot([0, 3], [i, i], color="#ccdadb", lw=1.1, zorder=1)
    ax.plot([i, i], [0, 3], color="#ccdadb", lw=1.1, zorder=1)
ax.add_patch(Circle((1.5, 1.5), sqrt(2.5), fill=False, color="#ab461f", lw=2, zorder=2))
ax.scatter(*zip(*circle), color="#b34826", edgecolors="white", linewidths=1.2, s=92, zorder=3)
ax.scatter(*zip(*(points-circle)), color="#1e4652", edgecolors="white", linewidths=1.2, s=92, zorder=3)
ax.set(xlim=(-.35,3.35), ylim=(-.35,3.35), aspect="equal")
ax.axis("off")
fig.savefig(Path(__file__).with_name("fourteen.png"), dpi=160, facecolor="white")
