"""Explore the Reactome functional-interaction (FI) network.

Usage: python analyze_reactome_FI.py <FIsInGene_*.txt[.zip]> [outdir] [ReactomePathways.gmt]
Writes <outdir>/report.md (<= 250 words) and <outdir>/figure.png.
If no GMT is given, ReactomePathways.gmt next to the FI file is used when present.
"""
import os
import sys
from collections import Counter

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

fi_path = sys.argv[1]
outdir = sys.argv[2] if len(sys.argv) > 2 else "out_reactome_FI"
gmt_path = sys.argv[3] if len(sys.argv) > 3 else os.path.join(os.path.dirname(fi_path), "ReactomePathways.gmt")
os.makedirs(outdir, exist_ok=True)

# --- Load (9 MB table, loaded fully) ---
df = pd.read_csv(fi_path, sep="\t", dtype={"Gene1": str, "Gene2": str})
genes = pd.unique(df[["Gene1", "Gene2"]].values.ravel())
deg = pd.concat([df.Gene1, df.Gene2]).value_counts()
annots = Counter(a.strip() for s in df.Annotation.dropna() for a in s.split(";"))

# --- Double edges ---
pair = df.apply(lambda r: tuple(sorted((r.Gene1, r.Gene2))), axis=1)
n_dup_pairs = int(pair.duplicated().sum())                        # same unordered pair listed twice
n_reverse = int(len(set(zip(df.Gene1, df.Gene2)) & set(zip(df.Gene2, df.Gene1)))) // 2  # A-B and B-A rows
n_self = int((df.Gene1 == df.Gene2).sum())
bidir = df.Direction.isin(["<->", "|-|", "<-|", "|->"])           # both genes act on each other
dir_counts = df.Direction.value_counts()

# --- Hierarchical pathways (inferred from GMT gene-set nesting; no relation file needed) ---
hier = None
if os.path.exists(gmt_path):
    pw = {}
    for line in open(gmt_path):
        f = line.rstrip("\n").split("\t")
        pw[f[1]] = (f[0], frozenset(f[2:]))
    items = sorted(pw.items(), key=lambda kv: len(kv[1][1]))
    nested = set()
    for i, (pid, (_, gs)) in enumerate(items):
        for pid2, (_, gs2) in items[i + 1:]:
            if gs <= gs2:
                nested.add(pid)
    identical = sum(c for c in Counter(g for _, g in pw.values()).values() if c > 1)
    gmt_genes = frozenset().union(*(g for _, g in pw.values()))
    hier = dict(n=len(pw), nested=len(nested), identical=identical,
                fi_in_gmt=len(set(genes) & gmt_genes), sizes=[len(g) for _, g in pw.values()])

# --- Report ---
r = ["# Reactome FI network",
     f"**File**: `{os.path.basename(fi_path)}`, {os.path.getsize(fi_path) / 1e6:.1f} MB, tab-separated, "
     f"{'zip' if fi_path.endswith('.zip') else 'uncompressed'}; loaded fully (not subsampled).",
     f"**Counts**: {len(df):,} interactions (rows) between {len(genes):,} genes; "
     f"median degree {deg.median():.0f}, max {deg.max():,} ({deg.idxmax()}).",
     "**Columns**: " + ", ".join(f"{c} ({t}, {df[c].isna().sum()} missing)" for c, t in df.dtypes.astype(str).items()) + ".",
     f"**Score**: {df.Score.min():.2f}-{df.Score.max():.2f}, {(df.Score == 1).mean():.0%} equal 1.00.",
     "**Direction**: " + ", ".join(f"`{k}` {v:,}" for k, v in dir_counts.items()) + ".",
     "**Top annotations**: " + ", ".join(f"{k} ({v:,})" for k, v in annots.most_common(6)) + ".",
     "## Double edges",
     f"Duplicate unordered pairs: {n_dup_pairs}; reciprocal rows (A-B and B-A): {n_reverse}; self-loops: {n_self}. "
     f"Each pair appears once, with Gene1 < Gene2 alphabetically: {bool((df.Gene1 < df.Gene2).all())}. "
     f"Bidirectional edges are encoded in one row via Direction (`<->`, `|-|`, `<-|`, `|->`): "
     f"{bidir.sum():,} rows ({bidir.mean():.1%}); undirected (`-`): {(df.Direction == '-').sum():,}.",
     "## Hierarchical pathways"]
if hier:
    r.append(f"The FI file has no pathway field. In `{os.path.basename(gmt_path)}` ({hier['n']:,} pathways, "
             f"{min(hier['sizes'])}-{max(hier['sizes'])} genes) {hier['nested']:,} pathways are gene-set subsets of a "
             f"larger one ({hier['identical']} share an identical gene set with another pathway), indicating the Reactome hierarchy is flattened "
             f"into overlapping sets. {hier['fi_in_gmt']:,}/{len(genes):,} FI genes occur in the GMT.")
else:
    r.append("No GMT found; hierarchy not assessed (the FI file itself has no pathway field).")
words = "\n\n".join(r).split(" ")
report = " ".join(words[:250]) + (" ..." if len(words) > 250 else "")
open(os.path.join(outdir, "report.md"), "w").write(report + "\n")
print(report)

# --- Figure: degree distribution and score histogram ---
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
ax[0].hist(deg, bins=100, log=True)
ax[0].set(xlabel="Gene degree", ylabel="Genes (log)", title="Degree distribution")
ax[1].hist(df.Score, bins=50)
ax[1].set(xlabel="FI score", ylabel="Interactions", title="Score distribution")
fig.tight_layout()
fig.savefig(os.path.join(outdir, "figure.png"), dpi=120)
