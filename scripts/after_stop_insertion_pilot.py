"""Test insertions after the first two +0 stops in the earlier pilot cohort."""

import argparse
import csv
from collections import Counter
from itertools import islice, product
from pathlib import Path


DATA = Path(__file__).resolve().parents[1] / "data"
STOPS = {"TAA", "TAG", "TGA"}
FIELDS = (
    "canonical_transcript_id", "status", "stop_triplet", "stop_start_cds_nt",
    "stop_end_cds_nt", "insert_after_cds_nt", "frame", "inserted_sequence",
    "distance_to_first_stop_codons", "codons_before_first_stop",
)


def stop_offsets(sequence):
    return (
        offset for offset in range(0, len(sequence) - 2, 3)
        if sequence[offset:offset + 3] in STOPS
    )


def load_cohort(pilot, model):
    csv.field_size_limit(10_000_000)
    with pilot.open(newline="", encoding="utf-8") as source:
        cohort = dict.fromkeys(row["canonical_transcript_id"] for row in csv.DictReader(source))
    sequences = {}
    with model.open(newline="", encoding="utf-8") as source:
        for row in csv.DictReader(source):
            transcript = row["canonical_transcript_id"]
            if transcript in cohort:
                if transcript in sequences:
                    raise ValueError(f"Duplicate model sequence for {transcript}")
                sequences[transcript] = row["simple_model_sequence"].upper()
    if missing := cohort.keys() - sequences.keys():
        raise ValueError(f"Missing model sequences for {', '.join(sorted(missing))}")
    return {transcript: sequences[transcript] for transcript in cohort}


def build_rows(sequences):
    datasets = {1: [], 2: []}
    for transcript, sequence in sequences.items():
        offsets = list(islice(stop_offsets(sequence), 2))
        for stop_number, rows in datasets.items():
            if len(offsets) < stop_number:
                rows.append({"canonical_transcript_id": transcript, "status": f"missing_stop{stop_number}"})
                continue

            offset = offsets[stop_number - 1]
            boundary = offset + 3
            for frame in (1, 2):
                # Match the simple insertion model's base order and Cartesian product.
                for bases in product("ATCG", repeat=frame):
                    insertion = "".join(bases)
                    first = next(stop_offsets(insertion + sequence[boundary:]), None)
                    before = first // 3 if first is not None else None
                    rows.append({
                        "canonical_transcript_id": transcript,
                        "status": "ok" if first is not None else "no_shifted_stop",
                        "stop_triplet": sequence[offset:boundary],
                        "stop_start_cds_nt": offset + 1,
                        "stop_end_cds_nt": boundary,
                        "insert_after_cds_nt": boundary,
                        "frame": f"+{frame}",
                        "inserted_sequence": insertion,
                        "distance_to_first_stop_codons": before + 1 if before is not None else None,
                        "codons_before_first_stop": before,
                    })
    return datasets


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cohort", type=Path, default=DATA / "stop_counts_by_transcript_early_sites_pilot.csv")
    parser.add_argument("--model", type=Path, default=DATA / "simple_model_sequences.csv")
    parser.add_argument("--output-dir", type=Path, default=DATA)
    args = parser.parse_args()

    datasets = build_rows(load_cohort(args.cohort, args.model))
    paths = {number: args.output_dir / f"after_stop{number}_pilot.csv" for number in datasets}
    for path in paths.values():
        if path.exists():
            parser.error(f"Output already exists at {path}. Choose a different --output-dir.")

    usable = {}
    for number, rows in datasets.items():
        path = paths[number]
        with path.open("x", newline="", encoding="utf-8") as destination:
            writer = csv.DictWriter(destination, fieldnames=FIELDS)
            writer.writeheader()
            writer.writerows(rows)
        usable[number] = {row["canonical_transcript_id"] for row in rows if "frame" in row}
        print(f"{path.name}: {len(usable[number])} usable transcripts; {dict(Counter(row['status'] for row in rows))}")
        for frame, insertion in (("+1", "A"), ("+2", "AA")):
            example = next((row for row in rows if row.get("frame") == frame
                            and row["inserted_sequence"] == insertion and row["status"] == "ok"), None)
            if example:
                print(example)
    print(f"Usable at both sites: {len(usable[1] & usable[2])}")


if __name__ == "__main__":
    main()
