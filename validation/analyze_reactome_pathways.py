"""Explore the Reactome pathway gene sets (GMT).

Usage: python validation/analyze_reactome_pathways.py <ReactomePathways.gmt> [outdir]
Writes <outdir>/report.md (<= 250 words) and <outdir>/figure.png (set sizes + Venn of the 3 largest top-level pathways).
GMT format: one pathway per line, tab-separated: name, stable ID, gene symbols...
"""
import os
import sys
from collections import Counter

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.sparse as sp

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
parents = set()                                                        # pathways containing a smaller one
for i, a in enumerate(order):
    for b in order[:i]:
        if df.genes[b] < df.genes[a]:
            parents.add(a)
            break
leaf = np.array(sorted(set(df.index) - parents))                       # lowest-level pathways
identical = sum(c for c in Counter(df.genes).values() if c > 1)
top = df.drop(index=list(nested))

# --- Gene-set overlap between pathways (sparse gene x pathway incidence matrix) ---
genes = sorted(gene_count)
gi = {g: i for i, g in enumerate(genes)}
ri = [gi[g] for gs in df.genes for g in gs]
ci = [j for j, gs in enumerate(df.genes) for _ in gs]
M = sp.csr_matrix((np.ones(len(ri), dtype=np.int32), (ri, ci)), shape=(len(genes), len(df)))
P = sp.triu(M.T @ M, k=1).tocoo()                                    # shared genes per pathway pair
size = df["size"].to_numpy()
jac = P.data / (size[P.row] + size[P.col] - P.data)
subset = P.data == np.minimum(size[P.row], size[P.col])               # one set inside the other
n_pairs = len(df) * (len(df) - 1) // 2
tl = top.index.to_numpy()
P_top = (M[:, tl].T @ M[:, tl]).toarray()
top_overlap = int((np.triu(P_top, k=1) > 0).sum())

# --- Genes in more than one pathway, and gene pairs sharing pathways ---
n_pw = pd.Series(np.asarray(M.sum(1)).ravel())                       # pathways per gene, all and leaf only
n_leaf = pd.Series(np.asarray(M[:, leaf].sum(1)).ravel())
multi, multi_leaf = n_pw[n_pw > 1], n_leaf[n_leaf > 1]
G = sp.triu(M @ M.T, k=1).tocoo()                                    # shared pathways per gene pair
GL = sp.triu(M[:, leaf] @ M[:, leaf].T, k=1).tocoo()
best = G.data.argmax()

# --- Report ---
r = ["# Reactome pathway gene sets",
     f"**File**: `{os.path.basename(gmt_path)}`, {os.path.getsize(gmt_path) / 1e6:.1f} MB, GMT (tab-separated, "
     f"no header, uncompressed); loaded fully (not subsampled).",
     f"**Counts**: {len(df):,} pathways, {len(gene_count):,} distinct gene symbols, "
     f"{df['size'].sum():,} pathway-gene memberships. Species prefixes: "
     + ", ".join(f"{k} {v:,}" for k, v in species.items()) + ".",
     f"**Fields**: name, stable ID (R-HSA-*), gene symbols (variable length), all strings. Duplicate "
     f"IDs/names/genes in a line: {df.id.duplicated().sum()}/{df.name.duplicated().sum()}/{(df.n_raw != df['size']).sum()}.",
     f"**Gene-set size**: median {df['size'].median():.0f}, range {df['size'].min()}-{df['size'].max():,}; "
     f"{(df['size'] < 5).sum():,} sets have < 5 genes, {(df['size'] > 500).sum()} have > 500.",
     f"**Pathways per gene**: median {pd.Series(gene_count).median():.0f}, max "
     f"{max(gene_count.values())} ({max(gene_count, key=gene_count.get)}). {len(multi):,} genes "
     f"({len(multi) / len(genes):.0%}) are in more than one pathway (mean {multi.mean():.1f}), as each is also in its "
     f"parents. In the {len(leaf):,} lowest-level pathways only: {len(multi_leaf):,} of {(n_leaf > 0).sum():,} genes "
     f"(mean {multi_leaf.mean():.1f}).",
     "## Overlap between pathways",
     f"{P.nnz:,} of {n_pairs:,} pathway pairs ({P.nnz / n_pairs:.1%}) share at least one gene; {subset.sum():,} of "
     f"them are nested, the other {(~subset).sum():,} overlap partially (median Jaccard {np.median(jac[~subset]):.2f}). "
     f"{top_overlap} of {len(tl) * (len(tl) - 1) // 2} top-level pairs share genes (Venn in figure).",
     "## Gene pairs sharing pathways",
     f"{G.nnz:,} gene pairs share at least one pathway, on average {G.data.mean():.1f} (median "
     f"{np.median(G.data):.0f}); most: {genes[G.row[best]]}-{genes[G.col[best]]} ({G.data[best]}). "
     f"Lowest-level only: {GL.nnz:,} pairs, mean {GL.data.mean():.1f}, max {GL.data.max()}.",
     "## Hierarchical pathways",
     f"No parent-child field, but {len(nested):,} of {len(df):,} pathways are contained in a larger one: "
     f"the hierarchy is flattened into overlapping sets. "
     f"{identical} pathways share an identical gene set with another. Only {len(top)} pathways are not contained in "
     f"any other (largest: " + ", ".join(top.nlargest(4, "size").name) + ")."]
words = "\n\n".join(r).split(" ")
report = " ".join(words[:250]) + (" ..." if len(words) > 250 else "")
open(os.path.join(outdir, "report.md"), "w").write(report + "\n")
print(report)

# --- Figure: gene-set sizes and Venn diagram of the 3 largest top-level pathways ---
fig, ax = plt.subplots(1, 2, figsize=(12, 5))
ax[0].hist(df["size"], bins=100, log=True)
ax[0].set(xlabel="Genes per pathway", ylabel="Pathways (log)", title="Reactome gene-set sizes")
three = top.nlargest(3, "size")
A, B, C = three.genes
xy = [(-0.6, 0.35), (0.6, 0.35), (0, -0.65)]
for (x, y), name, col in zip(xy, three.name, ["C0", "C1", "C2"]):
    ax[1].add_patch(plt.Circle((x, y), 1.1, alpha=0.3, color=col))
    ax[1].text(x * 1.3, y + (1.25 if y > 0 else -1.35), name, ha="center", fontsize=10, weight="bold")
regions = {(-1.1, 0.55): A - B - C, (1.1, 0.55): B - A - C, (0, -1.2): C - A - B, (0, 0.75): (A & B) - C,
           (-0.65, -0.35): (A & C) - B, (0.65, -0.35): (B & C) - A, (0, 0): A & B & C}
for (x, y), g in regions.items():
    ax[1].text(x, y, f"{len(g):,}", ha="center", va="center", fontsize=11)
ax[1].set(xlim=(-2.6, 2.6), ylim=(-2.4, 2.2), aspect="equal", title="Gene overlap, 3 largest top-level pathways")
ax[1].axis("off")
fig.tight_layout()
fig.savefig(os.path.join(outdir, "figure.png"), dpi=120)
