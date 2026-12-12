#!/usr/bin/env python3
"""Fig1F must join Entrez IDs by gene symbol, not by bitr() row position."""
from pathlib import Path

src = (Path(__file__).resolve().parents[1] / "code_figure" / "Figure1.R").read_text()
lines = src.splitlines()
code_lines = [s for s in lines if s.strip() and not s.lstrip().startswith("#")]
code = "\n".join(code_lines)


def first_match(pred):
    for i, line in enumerate(lines):
        if pred(line):
            return i
    raise AssertionError("no matching line")


assert "[-2251" not in code
assert "bitr(" in code
assert "match(gene, id_map$SYMBOL)" in code

bitr_idx = first_match(lambda s: "id_map <- bitr(" in s)
dup_idx = first_match(lambda s: "id_map <- id_map[!duplicated(id_map$SYMBOL)" in s)
match_idx = first_match(
    lambda s: "id_map$ENTREZID[match(gene, id_map$SYMBOL)]" in s
)
gsea_idx = first_match(lambda s: "pull(avg_log2FC, geneID)" in s)
assert bitr_idx < dup_idx < match_idx < gsea_idx


def align_entrez(symbols, bitr_rows):
    """Keep the first Entrez ID per symbol, then match input order."""
    first = {}
    for symbol, entrez in bitr_rows:
        if symbol not in first:
            first[symbol] = entrez
    return [first.get(symbol) for symbol in symbols]


symbols = ["GAPDH", "TP53", "ZZZ3", "MYC"]
# Reordered, 1-to-many extra row, and one unmapped gene omitted.
bitr_rows = [
    ("MYC", "4609"),
    ("GAPDH", "2597"),
    ("GAPDH", "999999"),
    ("TP53", "7157"),
]
got = align_entrez(symbols, bitr_rows)
assert got == ["2597", "7157", None, "4609"], got

# Positional drop of a hardcoded row (the old Fig1F pattern) mispairs IDs.
positional = [row[1] for i, row in enumerate(bitr_rows) if i != 2]
assert positional != [x for x in got if x is not None]

print("figure1 entrez alignment ok")
