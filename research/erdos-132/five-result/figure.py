"""Draw and check the two inclusion-maximal configurations."""
from collections import Counter
from itertools import combinations
from math import sqrt
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection


def squared(p, q):
    a, b = p[0] - q[0], p[1] - q[1]
    return a * a + a * b + b * b


def cartesian(p):
    i, j = p
    return j + i / 2, i * sqrt(3) / 2


def panel(ax, sites, row, title):
    counts = Counter(squared(p, q) for p, q in combinations(sites, 2))
    assert set(counts) == {1, 3, 4, 7, 9, 12, 13, 16}
    assert {d for d, count in counts.items() if count <= len(sites)} == {9, 12, 13, 16}
    segments = [(cartesian(p), cartesian(q)) for p, q in combinations(sites, 2)
                if squared(p, q) == 1]
    ax.add_collection(LineCollection(segments, colors="#9cb1b8", linewidths=1.1))
    marked = sorted(cartesian(p) for p in sites if p[0] == row)
    assert len(marked) == 5
    ax.plot(*zip(*marked), color="#c85a36", linewidth=3.0, zorder=2)
    for selected, color in [(False, "#23414b"), (True, "#b34627")]:
        coords = [cartesian(p) for p in sites if (p[0] == row) == selected]
        ax.scatter(*zip(*coords), s=67, color=color, edgecolors="white", linewidths=0.8, zorder=3)
    ax.set_aspect("equal")
    ax.margins(0.13)
    ax.axis("off")
    ax.set_title(title, fontsize=14, fontweight="semibold", color="#173a45", pad=12)


hexagon = [(i, j) for i in range(-2, 3) for j in range(-2, 3)
           if abs(i + j) <= 2]
other = [(i, j) for i, (lo, hi) in enumerate([(0, 3), (-1, 3), (-1, 2),
                                                (-1, 1), (-1, 0)])
         for j in range(lo, hi + 1)]
fig, axes = plt.subplots(1, 2, figsize=(7.1, 3.25), facecolor="white", layout="constrained")
panel(axes[0], other, 1, "18 points")
panel(axes[1], hexagon, 0, "19 points")
fig.savefig(Path(__file__).with_name("maximal-configurations.png"), dpi=160)
