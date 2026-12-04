# Reactome pathway gene sets

**File**: `ReactomePathways.gmt`, 1.0 MB, GMT (tab-separated, no header, uncompressed); loaded fully (not subsampled).

**Counts**: 2,868 pathways, 11,990 distinct gene symbols, 142,657 pathway-gene memberships. Species prefixes: HSA 2,868.

**Fields**: name, stable ID (R-HSA-*), gene symbols (variable length), all strings. Duplicate IDs/names/genes in a line: 0/0/0.

**Gene-set size**: median 16, range 1-2,622; 644 sets have < 5 genes, 34 have > 500.

**Pathways per gene**: median 6, max 456 (RPS27A). 11,990 genes (100%) are in more than one pathway (mean 11.9), as each is also in its parents. In the 1,354 lowest-level pathways only: 3,405 of 8,301 genes (mean 4.9).

## Overlap between pathways

365,136 of 4,111,278 pathway pairs (8.9%) share at least one gene; 18,806 of them are nested, the other 346,330 overlap partially (median Jaccard 0.02). 350 of 406 top-level pairs share genes (Venn in figure).

## Gene pairs sharing pathways

16,209,703 gene pairs share at least one pathway, on average 2.1 (median 1); most: RPS27A-UBA52 (449). Lowest-level only: 431,517 pairs, mean 1.5, max 92.

## Hierarchical pathways

No parent-child field, but 2,839 of 2,868 pathways are contained in a larger one: the hierarchy is flattened into overlapping sets. 422 pathways share an identical gene set with another. Only 29 pathways are not contained in any other (largest: Signal Transduction, Disease, Immune System, Metabolism).
