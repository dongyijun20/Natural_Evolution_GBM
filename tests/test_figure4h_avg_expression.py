"""Source check for the Figure 4H average-expression scatter."""

from pathlib import Path


def main() -> None:
    source = Path("code_figure/Figure4.R").read_text(encoding="utf-8")
    assert "avg_data <- AverageExpression" in source
    assert "plot_data <- avg_data" in source
    assert "avg_exp" not in source
    print("figure4h avg_data checks ok")


if __name__ == "__main__":
    main()
