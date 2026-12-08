import csv
from pathlib import Path


SUMMARY = (
    Path(__file__).resolve().parents[1]
    / "data"
    / "stop_counts_codons_1_to_10_full_summary.csv"
)


def main():
    with SUMMARY.open(newline="", encoding="utf-8") as source:
        results = {
            (int(row["insertion_after_codon"]), row["frame"]): row
            for row in csv.DictReader(source)
        }

    sites = sorted({site for site, _ in results})
    print(f"{'':>19}  {'Stops per 100':>17}  {'Codons before stop':>18}")
    print(f"{'After':>5}  {'Transcripts':>12}  {'+1':>8} {'+2':>8}  {'+1':>9} {'+2':>8}")

    for site in sites:
        plus1 = results[site, "+1"]
        plus2 = results[site, "+2"]
        count = int(plus1["transcripts_in_rate"])
        if count != int(plus2["transcripts_in_rate"]):
            raise ValueError(f"Transcript counts differ between frames at site {site}")

        rate1 = float(plus1["mean_stops_per_100_codons"])
        rate2 = float(plus2["mean_stops_per_100_codons"])
        before1 = float(plus1["mean_codons_before_first_stop"])
        before2 = float(plus2["mean_codons_before_first_stop"])
        print(
            f"{site:>5}  {count:>12,}  {rate1:>8.2f} {rate2:>8.2f}"
            f"  {before1:>9.2f} {before2:>8.2f}"
        )

    print()
    print("Transcript counts are for stop rates. First-stop distances are means.")
    print("One transcript was too short for sites 9 and 10.")


if __name__ == "__main__":
    main()
