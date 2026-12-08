"""Export the rounded presentation summary and plot the two stop-codon metrics."""

import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator


# Values are transcribed from the two-decimal terminal summary of the full run.
COLUMNS = (
    "after_codon", "transcripts_for_stop_rate",
    "plus1_stops_per_100_codons", "plus2_stops_per_100_codons",
    "plus1_mean_codons_before_first_stop", "plus2_mean_codons_before_first_stop",
)
ROWS = (
    (1, 19894, 4.98, 4.43, 36.07, 30.44),
    (2, 19894, 4.97, 4.43, 36.70, 30.34),
    (3, 19894, 4.98, 4.43, 36.72, 30.41),
    (4, 19894, 4.98, 4.43, 36.39, 30.35),
    (5, 19894, 4.98, 4.43, 36.25, 30.55),
    (6, 19894, 4.98, 4.43, 36.33, 30.50),
    (7, 19894, 4.98, 4.43, 36.18, 30.54),
    (8, 19894, 4.98, 4.43, 35.96, 30.63),
    (9, 19893, 4.99, 4.43, 35.79, 30.69),
    (10, 19893, 4.99, 4.43, 35.60, 30.74),
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path("figures"))
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    csv_path = args.output_dir / "stop_counts_by_codon_slide.csv"
    png_path = args.output_dir / "stop_counts_by_codon_slide.png"

    with csv_path.open("w", newline="", encoding="utf-8") as output:
        writer = csv.writer(output)
        writer.writerow(COLUMNS)
        writer.writerows(ROWS)

    sites, _, rate1, rate2, first1, first2 = zip(*ROWS)
    figure, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    panels = (
        (rate1, rate2, "Stops per 100 codons", (4.2, 5.2), 0.2),
        (first1, first2, "Mean codons before first stop", (28, 39), 2),
    )
    for axis, (plus1, plus2, label, limits, tick_step) in zip(axes, panels):
        axis.plot(sites, plus1, marker="o", color="#16649b", label="+1")
        axis.plot(sites, plus2, marker="s", color="#a84c17", label="+2")
        axis.set(xlabel="Insertion site (after codon)", ylabel=label,
                 xticks=sites, ylim=limits)
        axis.yaxis.set_major_locator(MultipleLocator(tick_step))
        axis.grid(axis="y", alpha=0.22)
        axis.spines[["top", "right"]].set_visible(False)

    handles, labels = axes[0].get_legend_handles_labels()
    figure.legend(handles, labels, loc="upper center", ncol=2, frameon=False)
    figure.text(
        0.5, 0.025,
        "19,894 transcripts at sites 1–8 and 19,893 at sites 9–10 for stop rates.",
        ha="center",
    )
    figure.tight_layout(rect=(0, 0.07, 1, 0.90))
    figure.savefig(png_path, dpi=300, bbox_inches="tight")
    plt.close(figure)
    print(f"Saved CSV: {csv_path}")
    print(f"Saved graph: {png_path}")


if __name__ == "__main__":
    main()
