"""Draw one exact eleven-site extremizer; x,y below are grid coordinates."""
from pathlib import Path
from math import sqrt

import matplotlib.pyplot as plt


height = sqrt(sqrt(2)-0.25)
def site(i,j):
    return i+j/2, height*j


fig, ax = plt.subplots(figsize=(6.3,3.8), layout="constrained")
for i in range(3):
    ax.plot(*zip(site(i,0),site(i,2)), color="#a6b1bf", linewidth=1.3, zorder=1)
for j in range(3):
    ax.plot(*zip(site(0,j),site(2,j)), color="#a6b1bf", linewidth=1.3, zorder=1)
for a,b in [((0,0),(3,0)),((-1,2),(2,2))]:
    ax.plot(*zip(site(*a),site(*b)),color="#bd4f24",linewidth=2,zorder=2)
grid = [site(i,j) for i in range(3) for j in range(3)]
ax.scatter(*zip(*grid),s=53,color="#1f3448",zorder=3)
extra = [site(-1,2),site(3,0)]
ax.scatter(*zip(*extra),s=89,marker="D",color="#bd4f24",edgecolor="white",linewidth=.9,zorder=4)
for xy,caption,offset in [(extra[0],"−u + 2v",(8,12)),(extra[1],"3u",(8,-15))]:
    ax.annotate(caption,xy,xytext=offset,textcoords="offset points",color="#873718",fontsize=12)
ax.set(xlim=(-.28,3.38),ylim=(-.30,2*height+.35),aspect="equal")
ax.axis("off")
fig.savefig(Path(__file__).with_name("eleven-grid.png"),dpi=165,facecolor="white")
