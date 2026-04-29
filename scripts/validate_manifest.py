#!/usr/bin/env python3

import argparse
import csv
from pathlib import Path


def parse_args():
    parser = argparse.ArgumentParser(description="Validate scRNA manifest input.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--preview", required=True)
    parser.add_argument("--sample-column", required=True)
    parser.add_argument("--matrix-column", required=True)
    return parser.parse_args()


def main():
    args = parse_args()
    input_path = Path(args.input)
    output_path = Path(args.output)
    preview_path = Path(args.preview)

    with input_path.open() as handle:
        reader = csv.DictReader(handle)
        fieldnames = reader.fieldnames or []
        required = {args.sample_column, args.matrix_column}
        missing = required.difference(fieldnames)
        if missing:
            raise SystemExit(f"Manifest missing required columns: {sorted(missing)}")

        rows = list(reader)

    if not rows:
        raise SystemExit("Manifest is empty.")

    seen = set()
    for row in rows:
        sample_id = row[args.sample_column].strip()
        matrix_dir = row[args.matrix_column].strip()
        if not sample_id:
            raise SystemExit("Each row must include a non-empty sample_id.")
        if sample_id in seen:
            raise SystemExit(f"Duplicate sample_id detected: {sample_id}")
        if not matrix_dir:
            raise SystemExit(f"Sample {sample_id} is missing a matrix directory.")
        seen.add(sample_id)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    with preview_path.open("w", newline="") as handle:
        preview_fields = [args.sample_column, args.matrix_column]
        writer = csv.DictWriter(handle, fieldnames=preview_fields, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row[field] for field in preview_fields})


if __name__ == "__main__":
    main()
