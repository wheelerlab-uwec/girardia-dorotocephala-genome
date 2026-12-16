"""Figure 1. Workflow schematic. Numbers are taken from METHODS.md (repo) and
results/validation/read_mapping_summary.tsv, results/qc/*/NanoStats.txt.
"""
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from figstyle import setup, save, OI, FULL_W

setup()

W, H = 100, 123
fig = plt.figure(figsize=(FULL_W, FULL_W * H / W * 0.98))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W)
ax.set_ylim(0, H)
ax.axis("off")


def tint(hexcol, f):
    h = hexcol.lstrip("#")
    r, g, b = (int(h[i:i + 2], 16) for i in (0, 2, 4))
    return "#%02X%02X%02X" % tuple(int(c + (255 - c) * f) for c in (r, g, b))


C = {"wet": OI["orange"], "asm": OI["blue"], "mito": OI["green"],
     "ann": OI["purple"], "out": OI["black"]}


def box(x, y, w, h, title, sub=None, kind="asm", bold=False, lw=0.8):
    """x, y = centre."""
    edge = C[kind]
    face = tint(edge, 0.85 if not bold else 0.65)
    p = FancyBboxPatch((x - w / 2, y - h / 2), w, h,
                       boxstyle="round,pad=0,rounding_size=1.2",
                       fc=face, ec=edge, lw=lw if not bold else 1.6, zorder=2)
    ax.add_patch(p)
    if sub:
        ax.text(x, y + h * 0.18, title, ha="center", va="center", fontsize=7.2,
                fontweight="bold", zorder=3)
        ax.text(x, y - h * 0.2, sub, ha="center", va="center", fontsize=6.2,
                color="#333333", zorder=3, linespacing=1.15)
    else:
        ax.text(x, y, title, ha="center", va="center", fontsize=7.2,
                fontweight="bold", zorder=3)
    return dict(x=x, y=y, w=w, h=h)


def arrow(p0, p1, style="-|>", ls="-", color="#444444", rad=0.0):
    a = FancyArrowPatch(p0, p1, arrowstyle=style, mutation_scale=7, lw=0.8,
                        color=color, ls=ls, zorder=1,
                        connectionstyle=f"arc3,rad={rad}", shrinkA=0, shrinkB=0)
    ax.add_patch(a)


def down(b1, b2, **k):
    arrow((b1["x"], b1["y"] - b1["h"] / 2), (b2["x"], b2["y"] + b2["h"] / 2), **k)


def right(b1, b2, **k):
    arrow((b1["x"] + b1["w"] / 2, b1["y"]), (b2["x"] - b2["w"] / 2, b2["y"]), **k)


# ---------------------------------------------------------------- main spine
MX, MW, BH = 22, 40, 6.6
gap = 8.9
ys = [H - 5 - i * gap for i in range(9)]
b_sample = box(MX, ys[0], MW, BH, "Sample",
               "20 pooled animals, clonal line MA-C2\n(starved 5 d, NAC mucus removal, flash-frozen)", "wet")
b_dna = box(MX, ys[1], MW, BH, "HMW DNA extraction",
            "GuSCN/sarkosyl lysis + CTAB cleanup (UWBC)\nmodal fragment ~20 kb", "wet")
b_seq = box(MX, ys[2], MW, BH, "ONT PromethION R10.4.1",
            "1 LSK114-XL library, 2 flow cells; Dorado SUP v4.3.0\n31.5 M reads, 192.6 Gb, read N50 13.0 kb", "wet")
b_filt = box(MX, ys[3], MW, BH, "Filtlong",
             "≥1 kb, best 80%\n11.7 M reads, 154.1 Gb, read N50 16.4 kb", "asm")
b_flye = box(MX, ys[4], MW, BH, "Flye 2.9.6",
             "2.60 Gb, 52,321 contigs, N50 91.1 kb", "asm")
b_pol = box(MX, ys[5], MW, BH, "Racon ×3 → Medaka",
            "2.63 Gb, N50 93.5 kb; BUSCO D 41.3%", "asm")
b_purge = box(MX, ys[6], MW, BH, "purge_dups",
              "depth cutoffs -l 5 -m 86 -u 306\nremoved 1.16 Gb; BUSCO D 12.1%", "asm")
b_fcs = box(MX, ys[7], MW, BH, "FCS-adaptor / FCS-GX cleaning",
            "7 contaminant contigs removed (79.3 kb)\nadaptors trimmed/split; contigs <1 kb removed", "asm")
b_prim = box(MX, ys[8], MW, BH + 1.0, "Primary assembly",
             "1.47 Gb, 21,035 contigs, contig N50 131.7 kb\nBUSCO C 66.1% (genome mode)", "asm", bold=True)
for a, b in zip([b_sample, b_dna, b_seq, b_filt, b_flye, b_pol, b_purge, b_fcs],
                [b_dna, b_seq, b_filt, b_flye, b_pol, b_purge, b_fcs, b_prim]):
    down(a, b)

# haplotigs branch
b_hap = box(53, ys[6], 15, BH, "Haplotigs", "1.16 Gb\n(GigaDB)", "asm")
right(b_purge, b_hap)

# ---------------------------------------------------------------- mitogenome
RX, RW = 82, 33
ax.text(RX, ys[3] + BH / 2 + 2.2, "Mitochondrial genome", ha="center", va="bottom",
        fontsize=7.5, fontweight="bold", color=C["mito"])
b_seed = box(53.5, ys[4], 17, BH, "Seed contig",
             "47.5 kb, 558×\n(BLAST; purged)", "mito")
b_msel = box(RX, ys[3], RW, BH, "Read selection",
             "filtered reads ≥3 kb, ≥80% aligned\nto seed: 19,782 reads (Filtlong 4 Mb)", "mito")
b_mfly = box(RX, ys[4], RW, BH, "Flye --nano-hq → Medaka",
             "21.8 kb circular contig; rotated to\nreference cox1 start; Medaka again", "mito")
b_mann = box(RX, ys[5], RW, BH, "MITOS2 + ARAGORN",
             "12 PCGs, 2 rRNAs, 22 tRNAs\n(manual curation)", "mito")
b_mito = box(RX, ys[6], RW, BH, "Mitogenome",
             "22,455 bp, circular\nGenBank QB207629", "mito", bold=True)
right(b_flye, b_seed)
right(b_filt, b_msel, ls=(0, (2, 1.5)))
arrow((53.5 + 8.5, ys[4] + 1.5), (RX - RW / 2, ys[3] - 2.0))
down(b_msel, b_mfly)
down(b_mfly, b_mann)
down(b_mann, b_mito)

# ---------------------------------------------------------------- annotation
top = ys[8] - BH / 2 - 4.5
r1 = top - 10.0
r2 = r1 - 11.0
bot = r2 - 3.7 - 3.0
OUT_Y = bot - 6.2
ann = FancyBboxPatch((2, 0), 96, 1, boxstyle="round,pad=0,rounding_size=1.5",
                     fc="none", ec=C["ann"], lw=0.8, ls=(0, (3, 2)), zorder=0)
ann.set_height(top - bot); ann.set_y(bot)
ax.add_patch(ann)
ax.text(3.5, top - 1.4, "Nuclear genome annotation", ha="left", va="top", fontsize=7.5,
        fontweight="bold", color=C["ann"])
arrow((MX, ys[8] - (BH + 1) / 2), (MX, top))

AW = 29
b_rep = box(18, r1, AW, 7.4, "RepeatModeler2 + RepeatMasker",
            "species library; soft-masked\n69.8% repeats", "ann")
b_rna = box(50, r1, AW, 7.4, "RNA-seq (PRJNA317859)",
            "4 MA-C2 runs → fastp →\nSTAR two-pass", "ann")
b_odb = box(82, r1, AW, 7.4, "Protein evidence",
            "OrthoDB 12, Metazoa", "ann")
b_trna = box(18, r2, AW, 7.4, "tRNAscan-SE 2",
             "EukHighConfidenceFilter\n2,245 tRNA genes", "ann")
b_brk = box(50, r2, AW, 7.4, "BRAKER3",
            "GeneMark-ETP + AUGUSTUS\n21,116 protein-coding genes", "ann", bold=True)
b_fun = box(82, r2, AW, 7.4, "eggNOG-mapper + InterProScan",
            "product names for 74.1% of genes\nBUSCO (proteins) C 75.5%", "ann")
down(b_rna, b_brk)
arrow((18 + 6, r1 - 3.7), (50 - AW / 2 + 3, r2 + 3.7))
arrow((82 - 6, r1 - 3.7), (50 + AW / 2 - 3, r2 + 3.7))
right(b_brk, b_fun)

# ---------------------------------------------------------------- outputs
# Genome assembly accession: set to the GCA_ once NCBI assigns it, then rerun.
GCA = ""
b_out = box(50, OUT_Y, 96, 7.0, "Submission: NCBI and GigaDB",
            "BioProject PRJNA1545025" + (f" · assembly {GCA}" if GCA else ""), "out", lw=0.8)
arrow((50, bot), (50, OUT_Y + 3.5))
# mito -> outputs along right edge
arrow((RX + RW / 2, ys[6]), (99.2, ys[6]), style="-")
arrow((99.2, ys[6]), (99.2, OUT_Y + 3.5 + 0.01), style="-")
ax.annotate("", xy=(98.1, OUT_Y + 3.5), xytext=(99.2, OUT_Y + 3.5 + 0.01),
            arrowprops=dict(arrowstyle="-|>", lw=0.8, color="#444444", mutation_scale=7,
                            shrinkA=0, shrinkB=0))

save(fig, "Fig1_workflow")
