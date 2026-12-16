"""Extract binned read-length histograms from NanoPlot plotly HTML files.

Usage: python3 extract_nanoplot_hist.py <NanoPlot html> <out.tsv>
Writes columns log10_length_bin_center, value (read count or bases, as in the html).
Source HTML: snakemake/results/qc/{initial_qc,filtered_qc}/*LogTransformed_HistogramReadlength.html
"""
import base64, json, re, sys
import numpy as np

def decode(a):
    if isinstance(a, dict):
        return np.frombuffer(base64.b64decode(a["bdata"]), dtype=np.dtype(a["dtype"]))
    return np.asarray(a)

html, out = sys.argv[1], sys.argv[2]
t = open(html).read()
m = re.search(r'Plotly\.newPlot\(\s*"[^"]+",\s*(\[.*?\])\s*,\s*\{', t, re.S)
tr = json.loads(m.group(1))[0]
x, y = decode(tr["x"]), decode(tr["y"])
with open(out, "w") as fh:
    fh.write("log10_length\tvalue\n")
    for a, b in zip(x, y):
        fh.write(f"{a:.6f}\t{b}\n")
print(out, len(x), "bins; sum =", y.sum())
