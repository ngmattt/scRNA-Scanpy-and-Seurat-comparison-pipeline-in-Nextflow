#!/usr/bin/env python3

import argparse
import csv
import json
from pathlib import Path


def parse_args():
    parser = argparse.ArgumentParser(description="Build a final markdown report.")
    parser.add_argument("--title", required=True)
    parser.add_argument("--comparison-csv", required=True)
    parser.add_argument("--comparison-md", required=True)
    parser.add_argument("--scanpy", required=True)
    parser.add_argument("--seurat", required=True)
    parser.add_argument("--output", required=True)
    return parser.parse_args()


def load_json(path):
    with open(path) as handle:
        return json.load(handle)


def load_csv(path):
    with open(path) as handle:
        return list(csv.DictReader(handle))


def summarize_annotations(summary):
    counts = {}
    for row in summary.get("cluster_annotations", []):
        label = row.get("predicted_cell_type", "Unknown")
        counts[label] = counts.get(label, 0) + 1
    return counts


def main():
    args = parse_args()
    scanpy = load_json(args.scanpy)
    seurat = load_json(args.seurat)
    comparison_rows = load_csv(args.comparison_csv)
    comparison_text = Path(args.comparison_md).read_text().strip()
    scanpy_annotations = summarize_annotations(scanpy)
    seurat_annotations = summarize_annotations(seurat)

    lines = [
        f"# {args.title}",
        "",
        "## Pipeline outputs",
        "",
        f"- Scanpy artifacts: `{scanpy['artifacts']}`",
        f"- Seurat artifacts: `{seurat['artifacts']}`",
        "",
        "## High-level comparison",
        "",
        "| Metric | Scanpy | Seurat |",
        "| --- | ---: | ---: |",
    ]

    for row in comparison_rows:
        lines.append(f"| {row['metric']} | {row['scanpy']} | {row['seurat']} |")

    lines.extend(
        [
            "",
            "## First-pass cell type labels",
            "",
            f"- Scanpy cluster labels: `{scanpy_annotations}`",
            f"- Seurat cluster labels: `{seurat_annotations}`",
            "",
            "## Next analysis ideas",
            "",
            "- Review the cluster marker CSV files and confirm whether the heuristic labels match expected PBMC biology.",
            "- Compare marker-gene rankings per cluster across frameworks and build a cluster-to-cluster correspondence table.",
            "- Test differential expression between control and IFN-beta cells within matched annotated cell types.",
            "",
            "## Embedded comparison notes",
            "",
            comparison_text,
            "",
        ]
    )

    Path(args.output).write_text("\n".join(lines))


if __name__ == "__main__":
    main()
