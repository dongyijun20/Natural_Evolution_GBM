#!/usr/bin/env python3
"""Figure 3/4 follow-on crashes after objects exist: path mismatch and numeric matrix clobber."""
from pathlib import Path

root = Path(__file__).resolve().parents[1]
fig3 = (root / "code_figure" / "Figure3.R").read_text()
fig4 = (root / "code_figure" / "Figure4.R").read_text()
fig3_lines = fig3.splitlines()
fig4_lines = fig4.splitlines()


def first_match(lines, pred):
    for i, line in enumerate(lines):
        if pred(line):
            return i
    raise AssertionError("no matching line")


save_idx = first_match(
    fig3_lines, lambda s: "saveRDS(gene_list" in s and "gene_list_Fig3A" in s
)
assert "result/gene_list_Fig3A.rds" in fig3_lines[save_idx], (
    "Figure3 must write gene_list to result/, where Figure3G/4/5 read it"
)
assert "reference/gene_list_Fig3A.rds" not in fig3, (
    "Figure3 must not write gene_list to reference/ while later panels read result/"
)

cibersort_header = first_match(
    fig4_lines, lambda s: "CIBERSORTx Deconvolution" in s
)
gsva_after_cibersort = None
for i, line in enumerate(fig4_lines):
    if i > cibersort_header and "gsva(fpkm_data_TCGA," in line:
        gsva_after_cibersort = i
        break
if gsva_after_cibersort is None:
    raise AssertionError("Fig4F/G must still call gsva on fpkm_data_TCGA after CIBERSORTx export")
clobber_block = "\n".join(fig4_lines[cibersort_header:gsva_after_cibersort])
assert "fpkm_data_TCGA <- cbind(GeneSymbol" not in clobber_block, (
    "Fig4 CIBERSORTx export must not coerce fpkm_data_TCGA to character before later gsva"
)
assert "fpkm_for_cibersort" in clobber_block, (
    "CIBERSORTx bulk export should copy into a separate object"
)

bmdm_load = first_match(
    fig4_lines, lambda s: 'BMDM <- readRDS("result/BMDM_withXHsample_harmony.rds")' in s
)
bmdm_use = first_match(
    fig4_lines, lambda s: "GetAssayData(BMDM," in s
)
assert bmdm_load < bmdm_use, "BMDM must be loaded before CIBERSORTx reference GetAssayData"

assert not any(s.strip() == "clinical_data" for s in fig4_lines), (
    "stray clinical_data lookup aborts Fig4E onward"
)

print("figure3/figure4 follow-on path and numeric-matrix checks ok")
