"""Figure 3. Comparison with the 12 other triclad assemblies.
(a) Genome-mode BUSCO (metazoa_odb10, n = 954) per assembly.
(b) Contig N50 vs assembly size.

Sources (copied into src/data/):
  busco/short_summary.specific.metazoa_odb10.<accession|Gdor>.txt
      <- results/comparison/busco/<accession|Gdor>/
  planarian_genomes.tsv <- results/comparison/planarian_genomes.tsv
      (size and contig N50 from NCBI assembly reports; ours from SeqKit/QUAST)
"""
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from figstyle import setup, save, panel_label, DATA, OUT, OI, FULL_W

setup()

tab = pd.read_csv(DATA / "planarian_genomes.tsv", sep="\t")
tab["key"] = tab["accession"].where(tab["accession"].str.startswith("GCA"), "Gdor")


def busco(key):
    txt = open(DATA / "busco" / f"short_summary.specific.metazoa_odb10.{key}.txt").read()
    m = re.search(r"C:([\d.]+)%\[S:([\d.]+)%,D:([\d.]+)%\],F:([\d.]+)%,M:([\d.]+)%,n:(\d+)", txt)
    return dict(zip(["C", "S", "D", "F", "M", "n"], map(float, m.groups())))


b = pd.DataFrame([busco(k) for k in tab["key"]])
tab = pd.concat([tab.reset_index(drop=True), b], axis=1)
# sanity: summary files agree with the table
for col in "CSDFM":
    diff = (tab[col] - tab[f"BUSCO_{col}"]).abs().max()
    assert diff < 0.051, (col, diff)


def tech(t):
    t = t.lower()
    if "nanopore" in t:
        return "ONT"
    if "pacbio" in t:
        return "PacBio"
    return "Illumina"


tab["tech"] = tab["technology"].map(tech)
tab["sp_short"] = tab["species"].str.replace(r"^(\w)\w+ ", r"\1. ", regex=True)


def label(r):
    if r["key"] == "Gdor":
        return "$\\mathbfit{G.\\ dorotocephala}$ (this study)"
    sp = "$\\it{" + r["sp_short"].replace(" ", "\\ ") + "}$"
    if r["species"] == "Schmidtea mediterranea":
        sp += " (" + ("2024" if r["accession"] == "GCA_045838265.1" else "2018") + ")"
    return sp


tab["label"] = tab.apply(label, axis=1)
tab.to_csv(OUT / "fig3_plotted_values.tsv", sep="\t", index=False,
           columns=["species", "family", "assembly", "accession", "tech", "size_Mb",
                    "contig_N50_kb", "C", "S", "D", "F", "M", "n"])

fig = plt.figure(figsize=(FULL_W, 3.5))
gs = fig.add_gridspec(1, 2, width_ratios=[1.35, 1], wspace=0.78)
ax1 = fig.add_subplot(gs[0])
ax2 = fig.add_subplot(gs[1])

# ---- (a) BUSCO stacked bars ------------------------------------------------
cols = [("S", "Complete, single-copy", OI["blue"]),
        ("D", "Complete, duplicated", OI["skyblue"]),
        ("F", "Fragmented", OI["orange"]),
        ("M", "Missing", "#DDDDDD")]
ypos = np.arange(len(tab))[::-1]
left = np.zeros(len(tab))
for c, name, col in cols:
    ax1.barh(ypos, tab[c], left=left, color=col, height=0.72, label=name,
             edgecolor="white", linewidth=0.5)
    left += tab[c].values
for y, (_, r) in zip(ypos, tab.iterrows()):
    ax1.text(1.5, y, f"C {r['C']:.1f}%", va="center", ha="left", fontsize=6,
             color="white", fontweight="bold" if r["key"] == "Gdor" else "normal")
ax1.set_yticks(ypos)
ax1.set_yticklabels(tab["label"])
ax1.set_xlim(0, 100)
ax1.set_xlabel("BUSCOs (% of 954, metazoa_odb10, genome mode)")
ax1.tick_params(axis="y", length=0)
ax1.spines["left"].set_visible(False)
ax1.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=4, fontsize=6.3,
           handlelength=1, columnspacing=0.9, handletextpad=0.4, borderaxespad=0.3)
# family brackets
fam_col = "#666666"
for fam in tab["family"].unique():
    ys = ypos[(tab["family"] == fam).values]
    x = 101.5
    ax1.plot([x, x + 1, x + 1, x], [ys.max() + .35, ys.max() + .35, ys.min() - .35, ys.min() - .35],
             color=fam_col, lw=0.6, clip_on=False)
    ax1.text(x + 2.5, ys.mean(), fam, va="center", ha="left",
             fontsize=6, color=fam_col)
gi = int(np.where(tab["key"] == "Gdor")[0][0])
ax1.get_yticklabels()[gi].set_color("#000000")
panel_label(ax1, "a", x=-0.62, y=1.08)

# ---- (b) size vs contig N50 -------------------------------------------------
markers = {"ONT": ("o", OI["vermillion"]), "PacBio": ("s", OI["blue"]),
           "Illumina": ("^", OI["grey"])}
for t, (mk, col) in markers.items():
    d = tab[(tab["tech"] == t) & (tab["key"] != "Gdor")]
    ax2.scatter(d["size_Mb"] / 1000, d["contig_N50_kb"], marker=mk, s=22,
                facecolor=col, edgecolor="white", linewidth=0.5, zorder=3)
g = tab[tab["key"] == "Gdor"].iloc[0]
ax2.scatter(g["size_Mb"] / 1000, g["contig_N50_kb"], marker="o", s=70,
            facecolor=OI["vermillion"], edgecolor="black", linewidth=1.0, zorder=4)
ax2.set_yscale("log")
ax2.set_ylim(0.2, 50000)
ax2.set_xlim(0.35, 1.6)
ax2.set_xlabel("Assembly size (Gb)")
ax2.set_ylabel("Contig N50 (kb)")
ax2.set_yticks([1, 10, 100, 1000, 10000])
ax2.set_yticklabels(["1", "10", "100", "1,000", "10,000"])

# point labels: offsets in points, tuned by eye
offs = {
    "Gdor": (-6, 8, "right"),
    "GCA_045838265.1": (5, -3, "left"),
    "GCA_002600895.1": (5, -2, "left"),
    "GCA_044892525.1": (0, -7, "center"),
    "GCA_044892505.1": (5, -1, "left"),
    "GCA_001938525.1": (-5, 3, "right"),
    "GCA_001938485.1": (-5, 0, "right"),
    "GCA_046269625.1": (5, -4, "left"),
    "GCA_977020255.1": (5, 0, "left"),
    "GCA_046118255.1": (5, 0, "left"),
    "GCA_984798855.1": (5, 3, "left"),
    "GCA_037951405.1": (5, 0, "left"),
    "GCA_037834085.1": (5, 0, "left"),
}
for _, r in tab.iterrows():
    dx, dy, ha = offs[r["key"]]
    if r["key"] == "Gdor":
        txt = "$\\mathbfit{G.\\ dorotocephala}$"
    else:
        txt = "$\\it{" + r["sp_short"].replace(" ", "\\ ") + "}$"
        if r["species"] == "Schmidtea mediterranea":
            txt += " (" + ("2024" if r["accession"] == "GCA_045838265.1" else "2018") + ")"
    ax2.annotate(txt, (r["size_Mb"] / 1000, r["contig_N50_kb"]), xytext=(dx, dy),
                 textcoords="offset points", ha=ha, va="center", fontsize=6)
handles = [Line2D([], [], marker=mk, ls="", markerfacecolor=col, markeredgecolor="white",
                  markersize=5, label=t) for t, (mk, col) in markers.items()]
ax2.legend(handles=handles, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=3,
           fontsize=6.3, handletextpad=0.2, columnspacing=0.9, borderaxespad=0.3)
ax2.grid(axis="y", which="major", color="#EEEEEE", lw=0.5, zorder=0)
panel_label(ax2, "b", x=-0.2, y=1.08)

save(fig, "Fig3_triclad_comparison")
