"""Explore the Reactome pathway gene sets (GMT).

Usage: python validation/analyze_reactome_pathways.py <ReactomePathways.gmt> [outdir]
Writes <outdir>/report.md (<= 250 words) and <outdir>/figure.png.
GMT format: one pathway per line, tab-separated: name, stable ID, gene symbols...
"""
import os
import sys
from collections import Counter

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

gmt_path = sys.argv[1]
outdir = sys.argv[2] if len(sys.argv) > 2 else "out_reactome_pathways"
os.makedirs(outdir, exist_ok=True)

# --- Load (1 MB text, loaded fully) ---
rows = []
for line in open(gmt_path):
    f = line.rstrip("\n").split("\t")
    rows.append(dict(name=f[0], id=f[1], genes=frozenset(g for g in f[2:] if g), n_raw=len(f) - 2))
df = pd.DataFrame(rows)
df["size"] = df.genes.apply(len)
gene_count = Counter(g for gs in df.genes for g in gs)
species = Counter(i.split("-")[1] for i in df.id)

# --- Hierarchical pathways (inferred from gene-set nesting) ---
order = df.sort_values("size").index.tolist()
nested = set()
for i, a in enumerate(order):
    for b in order[i + 1:]:
        if df.genes[a] <= df.genes[b]:
            nested.add(a)
            break
identical = sum(c for c in Counter(df.genes).values() if c > 1)
top = df.drop(index=list(nested))

# --- Report ---
r = ["# Reactome pathway gene sets",
     f"**File**: `{os.path.basename(gmt_path)}`, {os.path.getsize(gmt_path) / 1e6:.1f} MB, GMT (tab-separated, "
     f"no header, uncompressed); loaded fully (not subsampled).",
     f"**Counts**: {len(df):,} pathways, {len(gene_count):,} distinct gene symbols, "
     f"{df['size'].sum():,} pathway-gene memberships. Species prefixes: "
     + ", ".join(f"{k} {v:,}" for k, v in species.items()) + ".",
     f"**Fields**: name (str), stable ID (str, R-HSA-*), gene symbols (variable length). "
     f"Duplicate IDs: {df.id.duplicated().sum()}; duplicate names: {df.name.duplicated().sum()}; "
     f"empty or repeated genes within a line: {(df.n_raw != df['size']).sum()}.",
     f"**Gene-set size**: median {df['size'].median():.0f}, range {df['size'].min()}-{df['size'].max():,}; "
     f"{(df['size'] < 5).sum():,} sets have < 5 genes, {(df['size'] > 500).sum()} have > 500.",
     f"**Pathways per gene**: median {pd.Series(gene_count).median():.0f}, max "
     f"{max(gene_count.values())} ({max(gene_count, key=gene_count.get)}).",
     "## Hierarchical pathways",
     f"The GMT has no parent-child field, but {len(nested):,} of {len(df):,} pathways have a gene set contained in a "
     f"larger pathway's, so parent and sub-pathways are both listed (hierarchy flattened into overlapping sets). "
     f"{identical} pathways share an identical gene set with another. Only {len(top)} pathways are not contained in "
     f"any other (largest: " + ", ".join(top.nlargest(4, "size").name) + ")."]
words = "\n\n".join(r).split(" ")
report = " ".join(words[:250]) + (" ..." if len(words) > 250 else "")
open(os.path.join(outdir, "report.md"), "w").write(report + "\n")
print(report)

# --- Figure: gene-set size distribution ---
fig, ax = plt.subplots(figsize=(6, 4))
ax.hist(df["size"], bins=100, log=True)
ax.set(xlabel="Genes per pathway", ylabel="Pathways (log)", title="Reactome gene-set sizes")
fig.tight_layout()
fig.savefig(os.path.join(outdir, "figure.png"), dpi=120)
