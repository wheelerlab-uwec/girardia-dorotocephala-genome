"""Figure 4. Circular map of the G. dorotocephala MA-C2 mitochondrial genome.

Sources (in src/data/), both written by extract_mito_tables.py from the annotated
GenBank file (QB207629, private until publication, so not in this repository):
  mito_features.tsv    gene coordinates
  mito_gc_windows.tsv  G+C count per 200 bp window, step 50 bp
"""
import re
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from figstyle import setup, save, DATA, OI

setup()

with open(DATA / "mito_gc_windows.tsv") as fh:
    meta = {k: int(v) for k, v in re.findall(r"(\w+)=(\d+)", fh.readline())}
    next(fh)                                        # column names
    gc_rows = [tuple(map(int, line.split())) for line in fh]
L = meta["length"]

feats = []
with open(DATA / "mito_features.tsv") as fh:
    next(fh)                                        # column names
    for line in fh:
        kind, gene, strand, partial, parts = line.rstrip("\n").split("\t")
        feats.append(dict(kind=kind, gene=gene, strand=-1 if strand == "-" else 1,
                          partial=partial == "yes",
                          parts=[tuple(map(int, p.split("-"))) for p in parts.split(",")]))
print(len(feats), "features;",
      {k: sum(f["kind"] == k for f in feats) for k in ("CDS", "rRNA", "tRNA")})

colors = {"CDS": OI["blue"], "rRNA": OI["orange"], "tRNA": OI["green"]}


def ang(pos):
    """Genome position (1-based) -> polar angle (clockwise from top)."""
    return 2 * np.pi * (pos - 1) / L


fig = plt.figure(figsize=(4.2, 4.2))
ax = fig.add_axes([0.08, 0.08, 0.84, 0.84], projection="polar")
ax.set_theta_zero_location("N")
ax.set_theta_direction(-1)
ax.set_ylim(0, 10.4)
ax.axis("off")

R_IN, R_OUT = 7.2, 8.0
# backbone
t = np.linspace(0, 2 * np.pi, 720)
ax.plot(t, np.full_like(t, (R_IN + R_OUT) / 2), color="#BBBBBB", lw=0.8, zorder=1)

# GC content ring (window 200 bp, step 50 bp), drawn as deviation from mean
win = meta["window"]
pos = np.array([p for p, _ in gc_rows])
gc = np.array([n / win for _, n in gc_rows])
mean_gc = meta["gc_total"] / L
R_GC = 5.6
scale = 6.0
th = ang(pos + 1 + win / 2)
dev = (gc - mean_gc) * scale
ax.fill_between(th, R_GC, R_GC + np.clip(dev, 0, None), color="#666666", lw=0)
ax.fill_between(th, R_GC + np.clip(dev, None, 0), R_GC, color="#BBBBBB", lw=0)
ax.plot(t, np.full_like(t, R_GC), color="white", lw=0.4)

# features
label_items = []
for f in feats:
    for a, b in f["parts"]:
        t0, t1 = ang(a), ang(b + 1)
        ax.bar((t0 + t1) / 2, R_OUT - R_IN, width=(t1 - t0), bottom=R_IN,
               color=colors[f["kind"]], edgecolor="white", linewidth=0.3, zorder=3)
    # label position: midpoint of the whole feature (handles origin wrap)
    a0 = f["parts"][0][0]
    length = sum(b - a + 1 for a, b in f["parts"])
    mid = (a0 + length / 2) % L
    label_items.append((ang(mid), f))

# label placement: big genes inside the arc, tRNAs outside with repulsion
def tlabel(g):
    return g.replace("trn", "")


cds_rrna = [(a, f) for a, f in label_items if f["kind"] != "tRNA"]
trna = sorted([(a, f) for a, f in label_items if f["kind"] == "tRNA"], key=lambda x: x[0])

for a, f in cds_rrna:
    txt = f["gene"] + ("*" if f["partial"] else "")
    rot = np.degrees(-a)
    # keep text upright
    if np.pi / 2 < a < 3 * np.pi / 2:
        rot += 180
    ax.text(a, R_OUT + 0.75, txt, rotation=rot, ha="center", va="center",
            fontsize=7, fontstyle="italic", rotation_mode="anchor")

# tRNA labels inside the ring, repelled
min_sep = np.radians(5.2)
angles = np.array([a for a, _ in trna])
placed = angles.copy()
for _ in range(500):
    moved = False
    for i in range(len(placed) - 1):
        d = placed[i + 1] - placed[i]
        if d < min_sep:
            shift = (min_sep - d) / 2
            placed[i] -= shift
            placed[i + 1] += shift
            moved = True
    if not moved:
        break
R_T = 6.55
for (a, f), p in zip(trna, placed):
    ax.plot([a, a, p], [R_IN - 0.02, R_IN - 0.2, R_T + 0.28], color="#555555", lw=0.4, zorder=2)
    ax.text(p, R_T, tlabel(f["gene"]), ha="center", va="center", fontsize=5.8,
            color="#222222")

# position ticks every 2 kb
for k in range(0, L, 2000):
    a = ang(k + 1)
    ax.plot([a, a], [R_OUT + 0.05, R_OUT + 0.25], color="#555555", lw=0.5)
for k in range(0, L, 4000):
    a = ang(k + 1)
    rot = np.degrees(-a)
    if np.pi / 2 < a < 3 * np.pi / 2:
        rot += 180
    ax.text(a, R_OUT + 1.85, ("1" if k == 0 else f"{k // 1000} kb"), fontsize=5.8, color="#555555",
            ha="center", va="center", rotation=rot, rotation_mode="anchor")

# centre text
ax.text(0, 0, "", fontsize=1)
fig.text(0.5, 0.535, "Girardia dorotocephala", ha="center", fontsize=8.5,
         fontstyle="italic", fontweight="bold")
fig.text(0.5, 0.505, "MA-C2 mitochondrial genome", ha="center", fontsize=7.5)
fig.text(0.5, 0.468, f"{L:,} bp, circular", ha="center", fontsize=7.5)
fig.text(0.5, 0.438, f"GC {mean_gc*100:.1f}%  ·  genetic code 9", ha="center", fontsize=6.8,
         color="#555555")

handles = [Patch(color=colors["CDS"], label="Protein-coding (12)"),
           Patch(color="#666666", label="GC above mean"),
           Patch(color=colors["rRNA"], label="rRNA (2)"),
           Patch(color="#BBBBBB", label="GC below mean"),
           Patch(color=colors["tRNA"], label="tRNA (22)")]
fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=6.3,
           bbox_to_anchor=(0.5, -0.02), handlelength=1, columnspacing=1.0)
save(fig, "Fig4_mitogenome")
