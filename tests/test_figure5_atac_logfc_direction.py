"""Figure 5C ATAC logFC must use the same contrast as Figure 4A RNA.

edgeR exactTest's default pair is sorted factor levels. logFC is
abundance(second level) minus abundance(first level). Figure 4A selects
NC columns before Erastin columns and then labels the first three samples
Erastin, so the default logFC is Erastin minus NC. Figure 5C names the
BAM columns in true treatment order, so the same default pair is NC minus
Erastin and the RNA-vs-ATAC scatter flips every ATAC fold change.
"""

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def edger_numerator(labels):
    """Label whose mean is the numerator of default exactTest logFC."""
    levels = sorted(set(labels))
    return levels[1]


def rna_biological_numerator(fig4):
    select = re.search(
        r'select\(starts_with\("([^"]+)"\),\s*starts_with\("([^"]+)"\)\)',
        fig4,
    )
    group = re.search(
        r'group <- factor\(c\(rep\("([^"]+)", 3\),rep\("([^"]+)", 3\)\)\)',
        fig4,
    )
    assert select and group, "Figure 4A count select / group factor not found"
    first_cols, second_cols = select.group(1), select.group(2)
    first_label, second_label = group.group(1), group.group(2)
    # starts_with prefixes are "NC_" and "Erastin_".
    biology_of_label = {
        first_label: first_cols.rstrip("_"),
        second_label: second_cols.rstrip("_"),
    }
    return biology_of_label[edger_numerator([first_label, second_label])]


def test_figure5_atac_matches_figure4_rna_direction():
    fig4 = (ROOT / "code_figure" / "Figure4.R").read_text(encoding="utf-8")
    fig5 = (ROOT / "code_figure" / "Figure5.R").read_text(encoding="utf-8")
    want = rna_biological_numerator(fig4)
    assert want == "Erastin"

    erastin_bam = fig5.find("Erastin/Erastin.bam")
    nc_bam = fig5.find("NC/NC.bam")
    assert 0 <= erastin_bam < nc_bam, "Erastin BAM must be the first count column"
    assert 'colnames(count_matrix) <- c("Erastin", "NC")' in fig5
    assert 'group <- factor(c("Erastin", "NC"))' in fig5

    pair = re.search(
        r'exactTest\(dge,\s*pair = c\("([^"]+)", "([^"]+)"\),\s*dispersion = 0\.1\)',
        fig5,
    )
    assert pair, "Figure 5C exactTest must set pair explicitly"
    baseline, numerator = pair.group(1), pair.group(2)
    assert numerator == want
    assert baseline != numerator
    # Default pair on the correctly labeled ATAC groups is the opposite contrast.
    assert edger_numerator(["Erastin", "NC"]) != want


if __name__ == "__main__":
    test_figure5_atac_matches_figure4_rna_direction()
    print("figure5 ATAC logFC direction checks ok")
