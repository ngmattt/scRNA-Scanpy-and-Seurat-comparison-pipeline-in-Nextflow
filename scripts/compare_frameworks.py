#!/usr/bin/env python3

import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import pandas as pd
from matplotlib import pyplot as plt


IFN_SIGNATURE = {"ISG15", "IFIT1", "IFIT3", "MX1", "IFI6", "IFITM1", "OAS1", "OASL", "STAT1", "IRF7"}


def parse_args():
    parser = argparse.ArgumentParser(description="Compare Scanpy and Seurat summary outputs.")
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--sample-qc", required=True)
    parser.add_argument("--scanpy", required=True)
    parser.add_argument("--seurat", required=True)
    parser.add_argument("--scanpy-assignments", required=True)
    parser.add_argument("--seurat-assignments", required=True)
    parser.add_argument("--scanpy-condition-de", required=True)
    parser.add_argument("--seurat-condition-de", required=True)
    parser.add_argument("--scanpy-cluster-resolutions", required=True)
    parser.add_argument("--seurat-cluster-resolutions", required=True)
    parser.add_argument("--output-csv", required=True)
    parser.add_argument("--output-md", required=True)
    parser.add_argument("--cluster-correspondence-csv", required=True)
    parser.add_argument("--condition-de-overlap-csv", required=True)
    parser.add_argument("--composition-csv", required=True)
    parser.add_argument("--pseudobulk-feasibility-csv", required=True)
    parser.add_argument("--signature-overlap-csv", required=True)
    parser.add_argument("--figdir", required=True)
    return parser.parse_args()


def load_json(path):
    with open(path) as handle:
        return json.load(handle)


def load_csv_df(path):
    csv_path = Path(path)
    if not csv_path.exists() or csv_path.stat().st_size == 0:
        return pd.DataFrame()
    return pd.read_csv(csv_path)


def annotation_counts(summary):
    counts = {}
    for row in summary.get("cluster_annotations", []):
        label = row.get("predicted_cell_type", "Unknown")
        counts[label] = counts.get(label, 0) + 1
    return counts


def build_cluster_correspondence(scanpy_assignments, seurat_assignments, output_csv):
    merged = scanpy_assignments.merge(seurat_assignments, on="cell_id", suffixes=("_scanpy", "_seurat"), how="inner")
    if merged.empty:
        empty = pd.DataFrame(columns=["cluster_scanpy", "predicted_cell_type_scanpy", "cluster_seurat", "predicted_cell_type_seurat", "shared_cells", "scanpy_cluster_size", "seurat_cluster_size", "overlap_fraction_scanpy", "overlap_fraction_seurat", "jaccard_index"])
        empty.to_csv(output_csv, index=False)
        return empty
    overlap = (
        merged.groupby(["cluster_scanpy", "predicted_cell_type_scanpy", "cluster_seurat", "predicted_cell_type_seurat"])
        .size()
        .reset_index(name="shared_cells")
    )
    scanpy_sizes = merged.groupby("cluster_scanpy").size().rename("scanpy_cluster_size")
    seurat_sizes = merged.groupby("cluster_seurat").size().rename("seurat_cluster_size")
    overlap = overlap.merge(scanpy_sizes, on="cluster_scanpy").merge(seurat_sizes, on="cluster_seurat")
    overlap["overlap_fraction_scanpy"] = overlap["shared_cells"] / overlap["scanpy_cluster_size"]
    overlap["overlap_fraction_seurat"] = overlap["shared_cells"] / overlap["seurat_cluster_size"]
    overlap["jaccard_index"] = overlap["shared_cells"] / (overlap["scanpy_cluster_size"] + overlap["seurat_cluster_size"] - overlap["shared_cells"])
    overlap = overlap.sort_values(["shared_cells", "jaccard_index"], ascending=[False, False])
    overlap.to_csv(output_csv, index=False)
    return overlap


def build_de_overlap(scanpy_de, seurat_de, output_csv, top_n=20):
    if scanpy_de.empty:
        scanpy_de = pd.DataFrame(columns=["cell_type", "gene"])
    if seurat_de.empty:
        seurat_de = pd.DataFrame(columns=["cell_type", "gene"])
    scanpy_sets = {cell_type: set(df["gene"].head(top_n)) for cell_type, df in scanpy_de.groupby("cell_type")}
    seurat_sets = {cell_type: set(df["gene"].head(top_n)) for cell_type, df in seurat_de.groupby("cell_type")}
    rows = []
    for cell_type in sorted(set(scanpy_sets) | set(seurat_sets)):
        left = scanpy_sets.get(cell_type, set())
        right = seurat_sets.get(cell_type, set())
        union = left | right
        rows.append(
            {
                "cell_type": cell_type,
                "scanpy_top_genes": ",".join(sorted(left)),
                "seurat_top_genes": ",".join(sorted(right)),
                "shared_top_genes": ",".join(sorted(left & right)),
                "overlap_count": len(left & right),
                "jaccard_index": (len(left & right) / len(union)) if union else 0.0,
            }
        )
    df = pd.DataFrame(rows)
    if not df.empty:
        df = df.sort_values(["overlap_count", "jaccard_index"], ascending=[False, False])
    df.to_csv(output_csv, index=False)
    return df


def build_composition(assignments, framework, output_rows):
    counts = (
        assignments.groupby(["sample_id", "condition", "predicted_cell_type"])
        .size()
        .reset_index(name="cells")
    )
    sample_totals = counts.groupby("sample_id")["cells"].transform("sum")
    counts["framework"] = framework
    counts["fraction_within_sample"] = counts["cells"] / sample_totals
    output_rows.append(counts)


def build_pseudobulk_feasibility(manifest_df, assignments_df, output_csv):
    sample_meta = manifest_df[["sample_id", "condition", "donor_group"]].drop_duplicates()
    merged = assignments_df[["sample_id", "predicted_cell_type"]].drop_duplicates().merge(sample_meta, on="sample_id", how="left")
    rows = []
    for cell_type, df in merged.groupby("predicted_cell_type"):
        counts = df.groupby("condition")["sample_id"].nunique().to_dict()
        baseline = int(counts.get("control", 0) + counts.get("unstimulated", 0))
        stimulated = int(counts.get("ifn_beta", 0))
        rows.append(
            {
                "cell_type": cell_type,
                "baseline_replicates": baseline,
                "stimulated_replicates": stimulated,
                "pseudobulk_ready": baseline >= 2 and stimulated >= 2,
                "note": "Needs >=2 independent biological replicates per condition."
            }
        )
    df = pd.DataFrame(rows).sort_values("cell_type")
    df.to_csv(output_csv, index=False)
    return df


def build_signature_overlap(scanpy_de, seurat_de, output_csv):
    rows = []
    frameworks = {"scanpy": scanpy_de, "seurat": seurat_de}
    for framework, df in frameworks.items():
        if df.empty:
            continue
        for cell_type, sub in df.groupby("cell_type"):
            genes = set(sub["gene"].astype(str))
            shared = sorted(genes & IFN_SIGNATURE)
            rows.append(
                {
                    "framework": framework,
                    "cell_type": cell_type,
                    "interferon_genes_detected": ",".join(shared),
                    "interferon_gene_count": len(shared),
                }
            )
    out = pd.DataFrame(rows)
    if not out.empty:
        out = out.sort_values(["interferon_gene_count", "framework"], ascending=[False, True])
    out.to_csv(output_csv, index=False)
    return out


def write_comparison_figures(correspondence, de_overlap, composition_df, signature_df, figdir):
    figdir.mkdir(parents=True, exist_ok=True)

    if not correspondence.empty:
        top = correspondence.head(12).copy()
        labels = [f"S{row.cluster_scanpy}-R{row.cluster_seurat}" for row in top.itertuples()]
        plt.figure(figsize=(10, 4))
        plt.bar(labels, top["jaccard_index"], color="#457b9d")
        plt.xticks(rotation=45, ha="right")
        plt.ylabel("Jaccard index")
        plt.title("Top Scanpy-Seurat cluster correspondences")
        plt.tight_layout()
        plt.savefig(figdir / "cluster_correspondence_jaccard.png", dpi=150)
        plt.close()

    if not de_overlap.empty:
        top = de_overlap.head(12).copy()
        plt.figure(figsize=(8, 4))
        plt.bar(top["cell_type"], top["overlap_count"], color="#2a9d8f")
        plt.xticks(rotation=45, ha="right")
        plt.ylabel("Shared top DE genes")
        plt.title("DE overlap by cell type")
        plt.tight_layout()
        plt.savefig(figdir / "de_overlap_by_celltype.png", dpi=150)
        plt.close()

    if not composition_df.empty:
        top = composition_df.copy()
        pivot = top.pivot_table(index="sample_id", columns="predicted_cell_type", values="fraction_within_sample", aggfunc="sum", fill_value=0)
        bottom = None
        plt.figure(figsize=(10, 5))
        for cell_type in pivot.columns:
            values = pivot[cell_type].values
            plt.bar(pivot.index, values, bottom=bottom, label=cell_type)
            bottom = values if bottom is None else bottom + values
        plt.xticks(rotation=45, ha="right")
        plt.ylabel("Fraction within sample")
        plt.title("Cell type composition by sample")
        plt.legend(bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=7)
        plt.tight_layout()
        plt.savefig(figdir / "celltype_composition_by_sample.png", dpi=150)
        plt.close()

    if not signature_df.empty:
        sig = signature_df.head(12).copy()
        labels = [f"{row.framework}:{row.cell_type}" for row in sig.itertuples()]
        plt.figure(figsize=(10, 4))
        plt.bar(labels, sig["interferon_gene_count"], color="#e76f51")
        plt.xticks(rotation=45, ha="right")
        plt.ylabel("IFN genes detected")
        plt.title("Interferon signature recovery")
        plt.tight_layout()
        plt.savefig(figdir / "interferon_signature_recovery.png", dpi=150)
        plt.close()


def main():
    args = parse_args()
    manifest_df = load_csv_df(args.manifest)
    sample_qc = load_csv_df(args.sample_qc)
    scanpy = load_json(args.scanpy)
    seurat = load_json(args.seurat)
    scanpy_assignments = load_csv_df(args.scanpy_assignments)
    seurat_assignments = load_csv_df(args.seurat_assignments)
    scanpy_de = load_csv_df(args.scanpy_condition_de)
    seurat_de = load_csv_df(args.seurat_condition_de)
    scanpy_cluster_res = load_csv_df(args.scanpy_cluster_resolutions)
    seurat_cluster_res = load_csv_df(args.seurat_cluster_resolutions)

    rows = [
        ("n_samples", scanpy["n_samples"], seurat["n_samples"]),
        ("n_cells", scanpy["n_cells"], seurat["n_cells"]),
        ("n_genes", scanpy["n_genes"], seurat["n_genes"]),
        ("n_clusters", scanpy["n_clusters"], seurat["n_clusters"]),
        ("mean_ifn_score", scanpy.get("mean_ifn_score", ""), seurat.get("mean_ifn_score", "")),
    ]

    scanpy_ann = annotation_counts(scanpy)
    seurat_ann = annotation_counts(seurat)
    correspondence = build_cluster_correspondence(scanpy_assignments, seurat_assignments, args.cluster_correspondence_csv)
    de_overlap = build_de_overlap(scanpy_de, seurat_de, args.condition_de_overlap_csv)

    composition_parts = []
    build_composition(scanpy_assignments, "scanpy", composition_parts)
    build_composition(seurat_assignments, "seurat", composition_parts)
    composition_df = pd.concat(composition_parts, ignore_index=True) if composition_parts else pd.DataFrame()
    composition_df.to_csv(args.composition_csv, index=False)

    pseudobulk_df = build_pseudobulk_feasibility(manifest_df, scanpy_assignments, args.pseudobulk_feasibility_csv)
    signature_df = build_signature_overlap(scanpy_de, seurat_de, args.signature_overlap_csv)
    write_comparison_figures(correspondence, de_overlap, composition_df, signature_df, Path(args.figdir))

    with open(args.output_csv, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["metric", "scanpy", "seurat"])
        writer.writerows(rows)

    top_cluster_matches = correspondence.head(5).to_dict(orient="records")
    top_de_matches = de_overlap.head(5).to_dict(orient="records")
    top_signature = signature_df.head(6).to_dict(orient="records") if not signature_df.empty else []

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
            "## Workflow checks",
            "",
            "- Shared QC and doublet detection were run before framework-specific analysis.",
            f"- Sample-level QC rows: {sample_qc.shape[0]}",
            "",
            "## Annotation overview",
            "",
            f"- Scanpy predicted cluster labels: {scanpy_ann}",
            f"- Seurat predicted cluster labels: {seurat_ann}",
            "",
            "## Cluster sensitivity",
            "",
            f"- Scanpy resolutions tested: {scanpy_cluster_res.to_dict(orient='records') if not scanpy_cluster_res.empty else []}",
            f"- Seurat resolutions tested: {seurat_cluster_res.to_dict(orient='records') if not seurat_cluster_res.empty else []}",
            "",
            "## Strongest cluster correspondences",
            "",
            *[
                f"- Scanpy cluster {row['cluster_scanpy']} ({row['predicted_cell_type_scanpy']}) matches Seurat cluster {row['cluster_seurat']} ({row['predicted_cell_type_seurat']}) with {int(row['shared_cells'])} shared cells and Jaccard {row['jaccard_index']:.3f}"
                for row in top_cluster_matches
            ],
            "",
            "## Differential expression overlap by cell type",
            "",
            *[
                f"- {row['cell_type']}: {int(row['overlap_count'])} shared top genes; Jaccard {row['jaccard_index']:.3f}; shared genes [{row['shared_top_genes']}]"
                for row in top_de_matches
            ],
            "",
            "## Interferon signature recovery",
            "",
            *[
                f"- {row['framework']} {row['cell_type']}: {int(row['interferon_gene_count'])} IFN genes detected [{row['interferon_genes_detected']}]"
                for row in top_signature
            ],
            "",
            "## Pseudobulk readiness",
            "",
            f"- Per-cell-type pseudobulk feasibility: {pseudobulk_df.to_dict(orient='records') if not pseudobulk_df.empty else []}",
            "",
            "## Interpretation notes",
            "",
            "- Matching QC and doublet filtering across frameworks improve fairness of the comparison.",
            "- Cluster correspondence is more informative than comparing cluster counts alone.",
            "- Condition-level DE is exploratory here; replicate-aware pseudobulk inference depends on enough independent replicates per condition.",
            "- Comparison figures are written to the comparison figure directory for direct inspection.",
        ]
    )
    Path(args.output_md).write_text("\n".join(md_lines))


if __name__ == "__main__":
    main()
