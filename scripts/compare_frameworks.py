#!/usr/bin/env python3

import argparse
import csv
import json
from pathlib import Path


def parse_args():
    parser = argparse.ArgumentParser(description="Compare Scanpy and Seurat summary outputs.")
    parser.add_argument("--scanpy", required=True)
    parser.add_argument("--seurat", required=True)
    parser.add_argument("--output-csv", required=True)
    parser.add_argument("--output-md", required=True)
    return parser.parse_args()


def load_json(path):
    with open(path) as handle:
        return json.load(handle)


def annotation_counts(summary):
    counts = {}
    for row in summary.get("cluster_annotations", []):
        label = row.get("predicted_cell_type", "Unknown")
        counts[label] = counts.get(label, 0) + 1
    return counts


def main():
    args = parse_args()
    scanpy = load_json(args.scanpy)
    seurat = load_json(args.seurat)

    rows = [
        ("n_samples", scanpy["n_samples"], seurat["n_samples"]),
        ("n_cells", scanpy["n_cells"], seurat["n_cells"]),
        ("n_genes", scanpy["n_genes"], seurat["n_genes"]),
        ("n_clusters", scanpy["n_clusters"], seurat["n_clusters"]),
    ]
    scanpy_ann = annotation_counts(scanpy)
    seurat_ann = annotation_counts(seurat)

    with open(args.output_csv, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["metric", "scanpy", "seurat"])
        writer.writerows(rows)

    md_path = Path(args.output_md)
    md_lines = [
        "# Scanpy vs Seurat comparison",
        "",
        "| Metric | Scanpy | Seurat |",
        "| --- | ---: | ---: |",
    ]
    for metric, scanpy_value, seurat_value in rows:
        md_lines.append(f"| {metric} | {scanpy_value} | {seurat_value} |")

    md_lines.extend(
        [
            "",
            "## Annotation overview",
            "",
            f"- Scanpy predicted cluster labels: {scanpy_ann}",
            f"- Seurat predicted cluster labels: {seurat_ann}",
            "",
            "## Interpretation notes",
            "",
            "- Matching cell and sample counts suggest both frameworks filtered data similarly.",
            "- Cluster differences often come from graph construction defaults, normalization details, and implementation choices.",
            "- The annotation summaries are heuristic first-pass labels based on canonical PBMC marker genes and should be validated with marker tables and known biology.",
        ]
    )
    md_path.write_text("\n".join(md_lines))


if __name__ == "__main__":
    main()
