#!/usr/bin/env python3
"""Figure 2 cluster ids and bulk-expression objects must match later S0-S4 keys."""
from pathlib import Path

src = (Path(__file__).resolve().parents[1] / "code_figure" / "Figure2.R").read_text()
lines = src.splitlines()


def first_match(pred):
    for i, line in enumerate(lines):
        if pred(line):
            return i
    raise AssertionError("no matching line")


assign_idx = first_match(lambda s: "BMDM$subcluster <- paste0(" in s)
assert 'paste0("S", BMDM$seurat_clusters)' in lines[assign_idx], (
    "subcluster ids must be S0..S4 so rename/factor/S2 scores match"
)
assert 'paste0("S_",' not in src, "underscore prefix S_0 never matches S0/S2 keys"

rename_idx = first_match(lambda s: 'BMDM$subcluster=="S0"' in s)
factor_idx = first_match(
    lambda s: 'factor(BMDM$subcluster, levels = c("S0", "S1", "S2", "S3", "S4"))' in s
)
assert assign_idx < rename_idx < factor_idx

tcga_load = first_match(lambda s: s.startswith("expression_TCGA <- readRDS("))
fpkm = first_match(lambda s: "assay(expression_TCGA," in s)
assert tcga_load < fpkm, "FPKM assay must use the loaded expression_TCGA object"
assert "assay(expression_data," not in src
assert "rowData(expression_data)" not in src

markers_def = first_match(lambda s: s.startswith("markers_list <- markers_df %>%"))
s2_use = first_match(lambda s: "markers_list$S2" in s and "intersect" in s)
assert markers_def < s2_use, "TCGA/CGGA correlation must use markers_list$S2"
assert "marker_list$S2" not in src

print("figure2 cluster ids and bulk-expression objects ok")
