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
    parser.add_argument("--cluster-correspondence-csv", required=True)
    parser.add_argument("--condition-de-overlap-csv", required=True)
    parser.add_argument("--composition-csv", required=True)
    parser.add_argument("--pseudobulk-feasibility-csv", required=True)
    parser.add_argument("--signature-overlap-csv", required=True)
    parser.add_argument("--sample-qc-csv", required=True)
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


def format_cell_types(summary):
    cell_types = summary.get("de_cell_types", [])
    return ", ".join(cell_types) if cell_types else "None detected"


def main():
    args = parse_args()
    scanpy = load_json(args.scanpy)
    seurat = load_json(args.seurat)
    comparison_rows = load_csv(args.comparison_csv)
    comparison_text = Path(args.comparison_md).read_text().strip()
    cluster_rows = load_csv(args.cluster_correspondence_csv)
    de_overlap_rows = load_csv(args.condition_de_overlap_csv)
    composition_rows = load_csv(args.composition_csv)
    pseudobulk_rows = load_csv(args.pseudobulk_feasibility_csv)
    signature_rows = load_csv(args.signature_overlap_csv)
    sample_qc_rows = load_csv(args.sample_qc_csv)

    scanpy_annotations = summarize_annotations(scanpy)
    seurat_annotations = summarize_annotations(seurat)
    scanpy_de_types = format_cell_types(scanpy)
    seurat_de_types = format_cell_types(seurat)

    lines = [
        f"# {args.title}",
        "",
        "## Workflow coverage",
        "",
        "- Input preparation and manifest validation",
        "- Shared sample QC and doublet detection",
        "- Normalization, feature selection, PCA, graph construction, UMAP, and clustering in Scanpy and Seurat",
        "- Marker discovery, heuristic annotation, cluster correspondence, and condition-level DE comparison",
        "- Composition analysis, interferon-signature interpretation, and pseudobulk feasibility checks",
        "",
        "## Pipeline outputs",
        "",
        f"- Scanpy artifacts: `{scanpy['artifacts']}`",
        f"- Seurat artifacts: `{seurat['artifacts']}`",
        "- QC figures: `qc_figures/` in the QC output directory",
        "- Comparison figures: `comparison_figures/` in the comparison output directory",
        "",
        "## Sample QC",
        "",
        *[
            f"- {row['sample_id']}: {row['n_cells_input']} input cells, median {row['median_genes']} genes/cell, median {row['median_pct_mt']}% mitochondrial, predicted doublet fraction {row['predicted_doublet_fraction']}"
            for row in sample_qc_rows
        ],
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
            "## Condition-specific signal recovered",
            "",
            f"- Scanpy cell types with exploratory control-vs-IFN-beta DE: `{scanpy_de_types}`",
            f"- Seurat cell types with exploratory control-vs-IFN-beta DE: `{seurat_de_types}`",
            "",
            "## Strongest cluster correspondences",
            "",
            *[
                f"- Scanpy cluster {row['cluster_scanpy']} -> Seurat cluster {row['cluster_seurat']} with {row['shared_cells']} shared cells and Jaccard {row['jaccard_index']}"
                for row in cluster_rows[:5]
            ],
            "",
            "## Differential expression overlap",
            "",
            *[
                f"- {row['cell_type']}: {row['overlap_count']} shared top DE genes between frameworks"
                for row in de_overlap_rows[:5]
            ],
            "",
            "## Cell type composition snapshots",
            "",
            *[
                f"- {row['framework']} {row['sample_id']} {row['predicted_cell_type']}: {row['cells']} cells ({row['fraction_within_sample']})"
                for row in composition_rows[:12]
            ],
            "",
            "## Interferon signature recovery",
            "",
            *[
                f"- {row['framework']} {row['cell_type']}: {row['interferon_gene_count']} hallmark IFN genes [{row['interferon_genes_detected']}]"
                for row in signature_rows[:8]
            ],
            "",
            "## Pseudobulk feasibility",
            "",
            *[
                f"- {row['cell_type']}: baseline replicates={row['baseline_replicates']}, stimulated replicates={row['stimulated_replicates']}, pseudobulk_ready={row['pseudobulk_ready']}"
                for row in pseudobulk_rows
            ],
            "",
            "## Research interpretation",
            "",
            "- This pipeline now follows the main scRNA-seq workflow structure, but replicate-aware inferential DE still depends on the underlying study design.",
            "- For GSE96583, framework comparison and interferon-signature recovery are stronger conclusions than formal pseudobulk condition testing in every cell type.",
            "- The next best upgrade after this is reference-based annotation and, where the experiment allows it, true pseudobulk DE with independent replicates.",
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
