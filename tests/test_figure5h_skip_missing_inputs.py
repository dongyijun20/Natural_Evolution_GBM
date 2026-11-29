#!/usr/bin/env python3
"""Figure 5H is optional. Missing peaks/BAMs must not abort Fig5A-F table writes."""
from pathlib import Path

root = Path(__file__).resolve().parents[1]
src = (root / "code_figure" / "Figure5.R").read_text()

marker = "## Figure 5H review"
assert marker in src, "Figure5.R is missing the Fig5H review block"
block_start = src.index(marker)
table_write = src.index('write.table(net_plot, file = "tables/Fig5A.tsv"')
assert block_start < table_write, "Fig5H must run before Fig5A-F table export"

fig5h = src[block_start:table_write]
assert "file.exists(peak_path)" in fig5h, "Fig5H must check that the peak file exists"
assert "file.exists(erastin_bam)" in fig5h, "Fig5H must accept Erastin BAM or bigWig"
assert "file.exists(nc_bam)" in fig5h, "Fig5H must accept NC BAM or bigWig"
assert "stopifnot(system(" not in fig5h, "Fig5H must not abort the script with stopifnot(system(...))"
assert "skipping Fig5H_review" in fig5h, "Fig5H must skip with a warning when inputs are missing"


def fig5h_ready(has_deeptools, existing):
    peak = "data/CnT/NC1_peaks.narrowPeak"
    erastin_bam = "data/bulk_ATAC/Cleandata/Erastin/Erastin.bam"
    nc_bam = "data/bulk_ATAC/Cleandata/NC/NC.bam"
    erastin_bw = "tmp/Erastin.RPKM.bw"
    nc_bw = "tmp/NC.RPKM.bw"
    return (
        has_deeptools
        and peak in existing
        and (erastin_bw in existing or erastin_bam in existing)
        and (nc_bw in existing or nc_bam in existing)
    )


# Typical clone: deepTools on PATH, analysis data not in the git repo.
assert not fig5h_ready(True, set())
# Author machine with tools but without bulk ATAC BAMs.
assert not fig5h_ready(True, {"data/CnT/NC1_peaks.narrowPeak"})
# Cached bigWigs are enough; BAM files are not required on reruns.
assert fig5h_ready(
    True,
    {
        "data/CnT/NC1_peaks.narrowPeak",
        "tmp/Erastin.RPKM.bw",
        "tmp/NC.RPKM.bw",
    },
)
print("figure5h skip missing inputs ok")
