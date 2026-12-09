#!/usr/bin/env python3
"""Figure 3/4 must define objects before they are used, or regeneration aborts."""
from pathlib import Path

root = Path(__file__).resolve().parents[1]
fig3 = (root / "code_figure" / "Figure3.R").read_text().splitlines()
fig4 = (root / "code_figure" / "Figure4.R").read_text().splitlines()


def first_match(lines, pred):
    for i, line in enumerate(lines):
        if pred(line):
            return i
    raise AssertionError("no matching line")


hallmarks_def = first_match(
    fig3, lambda s: s.startswith("hallmarks <- msigdbr(")
)
hypoxia_use = first_match(
    fig3, lambda s: "hallmarks$gene_symbol" in s and "HALLMARK_HYPOXIA" in s
)
assert hallmarks_def < hypoxia_use, "hallmarks must be built before gene_list Hypoxia"

subtype_def = first_match(
    fig3, lambda s: s.startswith("TAM$TAM_subtype <-")
)
pie_use = first_match(
    fig3, lambda s: "count(position, TAM_subtype)" in s
)
assert subtype_def < pie_use, "TAM_subtype must be assigned before the Fig3C pie chart"

res_idx = first_match(fig4, lambda s: s.startswith("res <- topTags("))
erastin_idx = first_match(fig4, lambda s: s.startswith("erastin_induced_genes <-"))
res_block = "\n".join(fig4[res_idx:erastin_idx])
assert "intersection" not in res_block, (
    "Fig4A DE table must not use undefined intersection"
)
assert "interest_tf" not in res_block, (
    "Fig4A DE table must not use undefined interest_tf"
)
print("figure3/figure4 definitions ok")
