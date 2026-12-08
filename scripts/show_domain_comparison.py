"""Print the matched InterPro entry comparison from the MQP ZIP or its CSV."""

import argparse
import csv
import io
from pathlib import Path
from zipfile import ZipFile


CSV_NAME = "matched_domains_by_transcript.csv"
COUNT_COLUMNS = ("wildtype_distinct", "plus1_distinct", "plus2_distinct")
COMPARISONS = (
    ("Wild type vs. +1", COUNT_COLUMNS[0], COUNT_COLUMNS[1], "shared_wildtype_plus1"),
    ("Wild type vs. +2", COUNT_COLUMNS[0], COUNT_COLUMNS[2], "shared_wildtype_plus2"),
    ("+1 vs. +2", COUNT_COLUMNS[1], COUNT_COLUMNS[2], "shared_plus1_plus2"),
)


def read_interpro_rows(source):
    reader = csv.DictReader(source)
    required = {"transcript_id", "match_type", *COUNT_COLUMNS}
    required.update(shared for _, _, _, shared in COMPARISONS)
    if missing := required.difference(reader.fieldnames or ()):
        raise ValueError(f"Missing CSV columns: {', '.join(sorted(missing))}")

    rows = [row for row in reader if row["match_type"] == "InterPro"]
    if not rows or len({row["transcript_id"] for row in rows}) != len(rows):
        raise ValueError("Expected one InterPro row per transcript.")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help=f"Comparison ZIP or {CSV_NAME}")
    args = parser.parse_args()

    if args.input.suffix.lower() == ".zip":
        with ZipFile(args.input) as archive, archive.open(CSV_NAME) as member:
            with io.TextIOWrapper(member, encoding="utf-8-sig", newline="") as source:
                rows = read_interpro_rows(source)
    else:
        with args.input.open(encoding="utf-8-sig", newline="") as source:
            rows = read_interpro_rows(source)

    print("InterPro matches within the same transcript")
    print()
    print(f"{'Comparison':<20} {'Both scans':>12} {'Shared ID':>12}")
    for label, left, right, shared in COMPARISONS:
        paired = [row for row in rows if row[left] != "" and row[right] != ""]
        same_id = sum(int(row[shared]) > 0 for row in paired)
        print(f"{label:<20} {len(paired):>12,} {same_id:>12,}")

    triplets = [row for row in rows if all(row[column] != "" for column in COUNT_COLUMNS)]
    wildtype_only = 0
    no_hits = 0
    for row in triplets:
        wildtype, plus1, plus2 = (int(row[column]) for column in COUNT_COLUMNS)
        wildtype_only += wildtype > 0 and plus1 == plus2 == 0
        no_hits += wildtype == plus1 == plus2 == 0

    print()
    print(f"Transcripts with all three scans: {len(triplets):,}")
    print(f"InterPro hits in wild type only:  {wildtype_only:,}")
    print(f"No InterPro hits in any scan:     {no_hits:,}")
    print()
    print("Shared ID counts transcripts with at least one identical InterPro entry.")
    print("A missing scan is excluded. A completed scan can have zero hits.")
    print("Wild-type coverage is partial. The scans used different InterProScan versions.")


if __name__ == "__main__":
    main()
