"""Figure 2. (a) Read-length distribution, raw vs Filtlong-filtered reads.
(b) purge_dups read-depth histogram with the manual cutoffs.

Sources (copied into src/data/):
  readlen_{initial,filtered}_Non_weighted.tsv  <- extract_nanoplot_hist.py from
      results/qc/{initial_qc,filtered_qc}/Non_weightedLogTransformed_HistogramReadlength.html
  NanoStats_{raw,filtered}.txt  <- results/qc/{initial_qc,filtered_qc}/NanoStats.txt
  PB.stat, cutoffs              <- results/final/purge_dups/
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from figstyle import setup, save, panel_label, DATA, OI, FULL_W

setup()
# The published figure predates the Arial mathtext setting in figstyle.py: the
# "10" subscript in the y-axis label is in matplotlib's default math font.
plt.rcParams["mathtext.fontset"] = "dejavusans"


def nanostat(path, key):
    for line in open(path):
        if line.startswith(key):
            return float(line.split(":")[1].replace(",", ""))


def rebin(path, edges):
    """Re-bin NanoPlot's log-length bins onto common edges.

    Returns approximate bases per target bin (count x bin-centre length),
    normalised by how many source bins fell in each target bin so the two
    histograms (different NanoPlot bin widths) are comparable and unaliased.
    """
    d = pd.read_csv(path, sep="\t")
    src_w = np.median(np.diff(d["log10_length"]))
    bases = d["value"] * 10 ** d["log10_length"]
    idx = np.digitize(d["log10_length"], edges) - 1
    out = np.zeros(len(edges) - 1)
    n = np.zeros(len(edges) - 1)
    for i, b in zip(idx, bases):
        if 0 <= i < len(out):
            out[i] += b
            n[i] += 1
    tgt_w = np.diff(edges)
    with np.errstate(invalid="ignore", divide="ignore"):
        dens = np.where(n > 0, out / (n * src_w) * tgt_w, 0.0)
    return dens


fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(FULL_W, 2.5),
                               gridspec_kw={"wspace": 0.32})

# ---- (a) read length ------------------------------------------------------
step = 0.025
edges = np.arange(2.0, 5.85 + step, step)
centers = 10 ** ((edges[:-1] + edges[1:]) / 2)
raw = rebin(DATA / "readlen_initial_Non_weighted.tsv", edges) / 1e9
filt = rebin(DATA / "readlen_filtered_Non_weighted.tsv", edges) / 1e9

raw_n50 = nanostat(DATA / "NanoStats_raw.txt", "Read length N50")
filt_n50 = nanostat(DATA / "NanoStats_filtered.txt", "Read length N50")
raw_gb = nanostat(DATA / "NanoStats_raw.txt", "Total bases") / 1e9
filt_gb = nanostat(DATA / "NanoStats_filtered.txt", "Total bases") / 1e9
raw_n = nanostat(DATA / "NanoStats_raw.txt", "Number of reads") / 1e6
filt_n = nanostat(DATA / "NanoStats_filtered.txt", "Number of reads") / 1e6

ax1.fill_between(centers, raw, step="mid", color="#BBBBBB", alpha=0.8, lw=0,
                 label=f"All reads: {raw_n:.1f} M, {raw_gb:.1f} Gb, N50 {raw_n50/1e3:.1f} kb")
ax1.fill_between(centers, filt, step="mid", color=OI["blue"], alpha=0.55, lw=0)
ax1.step(centers, filt, where="mid", color=OI["blue"], lw=1.0,
         label=f"Filtered: {filt_n:.1f} M, {filt_gb:.1f} Gb, N50 {filt_n50/1e3:.1f} kb")
ax1.set_xscale("log")
ax1.set_xlim(100, 5e5)
ax1.set_ylim(0, max(raw.max(), filt.max()) * 1.32)
ax1.set_xlabel("Read length (bp)")
ax1.set_ylabel("Sequence (Gb per 0.025 log$_{10}$ bin)")
ax1.xaxis.set_major_formatter(FuncFormatter(
    lambda v, _: {1e2: "100", 1e3: "1 k", 1e4: "10 k", 1e5: "100 k"}.get(v, "")))
ax1.legend(loc="upper left", handlelength=1.2, borderaxespad=0.2, fontsize=6.5)
panel_label(ax1, "a")

# ---- (b) purge_dups depth -------------------------------------------------
pb = pd.read_csv(DATA / "PB.stat", sep="\t", header=None, names=["depth", "bp"])
pb = pb[pb["depth"] < pb["depth"].max()]          # last row is the >= 500 bin
cut = [int(x) for x in open(DATA / "cutoffs").read().split()]
low, mid, up = cut[0], cut[3], cut[5]               # calcuts -l 5 -m 86 -u 306

x, y = pb["depth"].values, pb["bp"].values / 1e6
ax2.fill_between(x, y, step="mid", color=OI["skyblue"], alpha=0.5, lw=0)
ax2.step(x, y, where="mid", color=OI["blue"], lw=0.9)
ax2.set_xlim(0, 360)
ax2.set_ylim(0, y[(x > 10)].max() * 1.25)
ax2.set_xlabel("Read depth (×)")
ax2.set_ylabel("Assembly bases (Mb)")

ytop = ax2.get_ylim()[1]
for v, lab in [(low, f"-l {low}"), (mid, f"-m {mid}"), (up, f"-u {up}")]:
    ax2.axvline(v, color=OI["vermillion"], lw=0.9, ls="--")
    ax2.text(v, ytop * 1.01, lab, color=OI["vermillion"], fontsize=6.5,
             va="bottom", ha="center")

# peaks (raw per-depth maxima on either side of the -m cutoff)
lo_mask = (x > 10) & (x < mid)
hi_mask = (x > mid) & (x < up)
p1 = x[lo_mask][np.argmax(y[lo_mask])]
p2 = x[hi_mask][np.argmax(y[hi_mask])]
for p, dx, dy in ((p1, 8, 0.10), (p2, 18, 0.12)):
    yy = y[x == p][0]
    ax2.annotate(f"peak ~{p}×" if p > mid else f"peak\n~{p}×", xy=(p, yy), xytext=(p + dx, yy + ytop * dy),
                 fontsize=6.5, ha="left",
                 arrowprops=dict(arrowstyle="-", lw=0.6, color="#333333"))
print("peaks:", p1, p2)
ax2.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:.0f}"))
panel_label(ax2, "b")

save(fig, "Fig2_reads_depth")
