"""Draw the four extremizers in the same orientation of the square grid."""

from itertools import product, combinations
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Circle


core = {(x, y) for x, y in product((-2, -1, 1, 2), repeat=2)
        if x*x+y*y == 5 and (x, y) != (2, 1)}
fig, panels = plt.subplots(1, 4, figsize=(10.8, 3.2), layout="constrained")
for ax, (e, f) in zip(panels, product((-1, 1), repeat=2)):
    extra = {(-1, 0), (1, 0), (0, 1), (0, -1), (3*e, 0), (0, 3*f)}
    def grid(pt):
        x, y = pt
        x, y = e*x, f*y
        return (3+x+y)/2, (3+x-y)/2
    for j in range(4):
        ax.plot([0, 3], [j, j], color="#dfdfdb", lw=0.8, zorder=0)
        ax.plot([j, j], [0, 3], color="#dfdfdb", lw=0.8, zorder=0)
    ax.add_patch(Circle((1.5, 1.5), (2.5)**0.5, fill=False, color="#c87631", lw=1.2))
    for pts, color in [(core, "#b55b16"), (extra, "#25415b")]:
        ax.scatter(*zip(*(grid(p) for p in pts)), color=color, s=60, zorder=3)
    n1 = sum((x-u)**2+(y-v)**2 == 2 for (x,y),(u,v) in combinations(core|extra,2))
    n3 = sum((x-u)**2+(y-v)**2 == 8 for (x,y),(u,v) in combinations(core|extra,2))
    ax.set_title(f"{n1} shortest pairs\n{n3} third-shortest pairs", fontsize=10)
    ax.set(xlim=(-.35,3.35), ylim=(-.35,3.35), aspect="equal")
    ax.axis("off")
fig.savefig(Path(__file__).with_name("thirteen.png"), dpi=160, bbox_inches="tight")
