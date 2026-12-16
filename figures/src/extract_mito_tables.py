"""Derive the two Figure 4 input tables from the annotated mitogenome GenBank file.

Usage: python3 extract_mito_tables.py <mitogenome.gbk>
Writes data/mito_features.tsv (gene coordinates) and data/mito_gc_windows.tsv
(G+C count in 200 bp windows every 50 bp, wrapping at the origin).
The GenBank record (QB207629) is private until publication, so the sequence is
not in this repository; these tables are all that fig4_mitogenome.py needs.
"""
import re
import sys
from figstyle import DATA

gbk = open(sys.argv[1]).read()
L = int(re.search(r"^LOCUS\s+\S+\s+(\d+) bp", gbk, re.M).group(1))
seq = "".join(re.sub(r"[\d\s/]", "", gbk.split("ORIGIN", 1)[1])).upper()
assert len(seq) == L, (len(seq), L)

feat_txt = gbk.split("FEATURES", 1)[1].split("ORIGIN", 1)[0]
with open(DATA / "mito_features.tsv", "w") as fh:
    fh.write("kind\tgene\tstrand\tpartial\tparts\n")
    for m in re.finditer(r"^ {5}(CDS|rRNA|tRNA)\s+(\S+)\n((?: {21}.*\n)+)", feat_txt, re.M):
        kind, loc, quals = m.groups()
        gene = re.search(r'/gene="([^"]+)"', quals).group(1)
        strand = "-" if "complement" in loc else "+"
        partial = "yes" if "<" in loc or ">" in loc else "no"
        parts = ",".join(f"{a}-{b}" for a, b in re.findall(r"<?(\d+)\.\.>?(\d+)", loc))
        fh.write(f"{kind}\t{gene}\t{strand}\t{partial}\t{parts}\n")

win, step = 200, 50
circ = seq + seq[:win]
with open(DATA / "mito_gc_windows.tsv", "w") as fh:
    fh.write(f"# length={L} gc_total={seq.count('G') + seq.count('C')} window={win} step={step}\n")
    fh.write("start0\tgc_count\n")
    for p in range(0, L, step):
        w = circ[p:p + win]
        fh.write(f"{p}\t{w.count('G') + w.count('C')}\n")
