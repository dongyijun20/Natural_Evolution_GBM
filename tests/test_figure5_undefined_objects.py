"""Source checks for Figure 5 undefined-object crashes."""

from pathlib import Path


def main() -> None:
    fig4 = Path("code_figure/Figure4.R").read_text(encoding="utf-8")
    fig5 = Path("code_figure/Figure5.R").read_text(encoding="utf-8")

    assert "tables/Fig4A_DE.tsv" in fig4
    assert "tables/Fig4A_DE.tsv" in fig5
    assert "read.table(\"tables/Fig4A_DE.tsv\"" in fig5

    assert "subsetByOverlaps(peak_gr, promoter_regions)" in fig5
    assert "SMF_promoter_region" not in fig5

    assert "findOverlaps(link_start, promoter_peaks_nupr1)" in fig5
    assert "countOverlaps(s, promoter_peaks_nupr1)" in fig5
    assert "promoter_peaks_nupr1$color" in fig5
    assert "findOverlaps(link_start, promoter_peaks)" not in fig5
    assert "promoter_peaks$color" not in fig5

    assert "if (exists(\"df_long2\"))" in fig5
    print("figure5 undefined-object checks ok")


if __name__ == "__main__":
    main()
