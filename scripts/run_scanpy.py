#!/usr/bin/env python3

import argparse
import csv
import json
from pathlib import Path

import anndata as ad
import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")

import scanpy as sc
from matplotlib import pyplot as plt


PBMC_MARKERS = {
    "CD4_T": ["IL7R", "LTB", "IL32", "MALAT1"],
    "CD8_T": ["NKG7", "CCL5", "GZMK", "TRAC", "IL32"],
    "NK": ["NKG7", "GNLY", "PRF1", "FCER1G", "TYROBP"],
    "B_cell": ["MS4A1", "CD79A", "CD79B", "HLA-DRA", "CD74"],
    "Plasma": ["JCHAIN", "MZB1", "SDC1", "XBP1"],
    "CD14_Mono": ["LYZ", "S100A8", "S100A9", "CTSS", "FCN1"],
    "FCGR3A_Mono": ["FCGR3A", "LST1", "IFITM3", "SAT1", "TYMP"],
    "Dendritic": ["FCER1A", "CST3", "HLA-DPA1", "CLEC10A"],
    "Platelet": ["PPBP", "PF4", "NRGN", "GNG11"],
    "Proliferating": ["MKI67", "TOP2A", "STMN1", "TYMS"],
}

IFN_SIGNATURE = {"ISG15", "IFIT1", "IFIT3", "MX1", "IFI6", "IFITM1", "OAS1", "OASL", "STAT1", "IRF7"}


def parse_args():
    parser = argparse.ArgumentParser(description="Run a standard Scanpy workflow.")
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--doublets", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--summary", required=True)
    parser.add_argument("--metrics", required=True)
    parser.add_argument("--species", default="human")
    parser.add_argument("--min-genes", type=int, default=200)
    parser.add_argument("--min-cells", type=int, default=3)
    parser.add_argument("--max-mt-pct", type=float, default=20)
    parser.add_argument("--n-top-genes", type=int, default=2000)
    parser.add_argument("--dims", type=int, default=30)
    parser.add_argument("--resolution", type=float, default=0.8)
    parser.add_argument("--cluster-resolutions", default="0.4,0.8,1.2")
    return parser.parse_args()


def load_manifest(path):
    with open(path) as handle:
        return list(csv.DictReader(handle))


def normalize_condition(condition):
    return "stimulated" if condition == "ifn_beta" else "baseline"


def load_doublets(path):
    df = pd.read_csv(path)
    return set(df.loc[df["predicted_doublet"] == True, "cell_id"].astype(str))


def read_sample(sample_row, doublets):
    sample_id = sample_row["sample_id"]
    matrix_dir = sample_row["matrix_dir"]
    adata = sc.read_10x_mtx(matrix_dir, var_names="gene_symbols", cache=False)
    adata.var_names_make_unique()
    adata.obs["barcode"] = adata.obs_names.astype(str)
    adata.obs["sample_id"] = sample_id
    adata.obs["condition"] = sample_row.get("condition", "unknown")
    adata.obs["condition_group"] = normalize_condition(sample_row.get("condition", "unknown"))
    adata.obs["donor_group"] = sample_row.get("donor_group", "unknown")
    adata.obs_names = [f"{sample_id}:{barcode}" for barcode in adata.obs["barcode"]]
    keep_mask = ~adata.obs_names.isin(doublets)
    return adata[keep_mask].copy()


def annotate_mito(adata, species):
    if species.lower() == "mouse":
        adata.var["mt"] = adata.var_names.str.startswith("mt-")
    else:
        adata.var["mt"] = adata.var_names.str.startswith("MT-")


def sanitize_markers(marker_dict):
    return {label: list(dict.fromkeys(genes)) for label, genes in marker_dict.items()}


def write_cluster_markers(adata, output_csv, cluster_key="leiden", top_n=10):
    sc.tl.rank_genes_groups(adata, cluster_key, method="wilcoxon", use_raw=True)
    groups = list(pd.Categorical(adata.obs[cluster_key]).categories)
    records = []
    for cluster_id in groups:
        marker_df = sc.get.rank_genes_groups_df(adata, group=cluster_id)
        for _, row in marker_df.head(top_n).iterrows():
            records.append(
                {
                    "cluster": cluster_id,
                    "gene": row["names"],
                    "score": float(row["scores"]),
                    "logfoldchanges": float(row["logfoldchanges"]) if pd.notna(row["logfoldchanges"]) else "",
                    "pvals_adj": float(row["pvals_adj"]) if pd.notna(row["pvals_adj"]) else "",
                }
            )
    pd.DataFrame(records).to_csv(output_csv, index=False)


def annotate_clusters(adata, marker_sets, output_csv):
    raw = adata.raw.to_adata() if adata.raw is not None else adata
    cluster_labels = adata.obs["leiden"].astype(str)
    annotation_rows = []
    for cluster_id in sorted(cluster_labels.unique(), key=int):
        cluster_mask = cluster_labels == cluster_id
        scores = {}
        for label, genes in marker_sets.items():
            present = [gene for gene in genes if gene in raw.var_names]
            if present:
                cluster_view = raw[cluster_mask.to_numpy(), present]
                scores[label] = float(np.asarray(cluster_view.X.mean()).ravel().mean())
        best_label = max(scores, key=scores.get) if scores else "Unknown"
        annotation_rows.append(
            {
                "cluster": cluster_id,
                "predicted_cell_type": best_label,
                "score": round(scores.get(best_label, 0.0), 4),
                "supporting_markers": ",".join(gene for gene in marker_sets.get(best_label, []) if gene in raw.var_names),
            }
        )
    annotation_df = pd.DataFrame(annotation_rows).sort_values("cluster", key=lambda s: s.astype(int))
    annotation_df.to_csv(output_csv, index=False)
    return annotation_df


def write_cell_assignments(adata, annotation_df, output_csv):
    cluster_to_label = dict(zip(annotation_df["cluster"].astype(str), annotation_df["predicted_cell_type"]))
    assignments = pd.DataFrame(
        {
            "cell_id": adata.obs_names.astype(str),
            "sample_id": adata.obs["sample_id"].astype(str).values,
            "condition": adata.obs["condition"].astype(str).values,
            "condition_group": adata.obs["condition_group"].astype(str).values,
            "donor_group": adata.obs["donor_group"].astype(str).values,
            "cluster": adata.obs["leiden"].astype(str).values,
        }
    )
    assignments["predicted_cell_type"] = assignments["cluster"].map(cluster_to_label).fillna("Unknown")
    assignments.to_csv(output_csv, index=False)
    return assignments


def write_condition_de(adata, assignments_df, output_csv, top_n=20, min_cells=25):
    results = []
    for cell_type in sorted(assignments_df["predicted_cell_type"].dropna().unique()):
        cell_ids = assignments_df.loc[assignments_df["predicted_cell_type"] == cell_type, "cell_id"]
        subset = adata[cell_ids.tolist(), :].copy()
        group_counts = subset.obs["condition_group"].value_counts().to_dict()
        baseline_n = int(group_counts.get("baseline", 0))
        stimulated_n = int(group_counts.get("stimulated", 0))
        if baseline_n < min_cells or stimulated_n < min_cells:
            continue
        subset.obs["condition_group"] = pd.Categorical(subset.obs["condition_group"], categories=["baseline", "stimulated"])
        sc.tl.rank_genes_groups(
            subset,
            groupby="condition_group",
            groups=["stimulated"],
            reference="baseline",
            method="wilcoxon",
            use_raw=True,
        )
        de_df = sc.get.rank_genes_groups_df(subset, group="stimulated").head(top_n)
        for _, row in de_df.iterrows():
            results.append(
                {
                    "cell_type": cell_type,
                    "gene": row["names"],
                    "score": float(row["scores"]),
                    "logfoldchanges": float(row["logfoldchanges"]) if pd.notna(row["logfoldchanges"]) else "",
                    "pvals_adj": float(row["pvals_adj"]) if pd.notna(row["pvals_adj"]) else "",
                    "baseline_cells": baseline_n,
                    "stimulated_cells": stimulated_n,
                }
            )
    pd.DataFrame(
        results,
        columns=["cell_type", "gene", "score", "logfoldchanges", "pvals_adj", "baseline_cells", "stimulated_cells"],
    ).to_csv(output_csv, index=False)
    return results


def write_cluster_resolution_summary(adata, resolutions, output_csv):
    rows = []
    for resolution in resolutions:
        key = f"leiden_{str(resolution).replace('.', '_')}"
        sc.tl.leiden(adata, resolution=resolution, key_added=key)
        counts = adata.obs[key].value_counts().sort_index()
        rows.append(
            {
                "resolution": resolution,
                "n_clusters": int(counts.shape[0]),
                "largest_cluster": int(counts.max()),
                "smallest_cluster": int(counts.min()),
            }
        )
    pd.DataFrame(rows).to_csv(output_csv, index=False)


def write_summary_figures(adata, assignments_df, outdir):
    figures_dir = outdir / "figures"
    figures_dir.mkdir(parents=True, exist_ok=True)

    cluster_counts = adata.obs["leiden"].value_counts().sort_index()
    plt.figure(figsize=(8, 4))
    plt.bar(cluster_counts.index.astype(str), cluster_counts.values, color="#457b9d")
    plt.xlabel("Leiden cluster")
    plt.ylabel("Cells")
    plt.title("Scanpy cluster sizes")
    plt.tight_layout()
    plt.savefig(figures_dir / "scanpy_cluster_sizes.png", dpi=150)
    plt.close()

    celltype_counts = assignments_df["predicted_cell_type"].value_counts()
    plt.figure(figsize=(8, 4))
    plt.bar(celltype_counts.index.astype(str), celltype_counts.values, color="#2a9d8f")
    plt.xticks(rotation=45, ha="right")
    plt.ylabel("Cells")
    plt.title("Scanpy predicted cell types")
    plt.tight_layout()
    plt.savefig(figures_dir / "scanpy_celltype_counts.png", dpi=150)
    plt.close()

    condition_order = ["baseline", "stimulated"]
    data = [
        adata.obs.loc[adata.obs["condition_group"] == condition, "ifn_score"].to_numpy()
        for condition in condition_order
    ]
    plt.figure(figsize=(6, 4))
    plt.boxplot(data, labels=condition_order)
    plt.ylabel("IFN module score")
    plt.title("Scanpy IFN score by condition")
    plt.tight_layout()
    plt.savefig(figures_dir / "scanpy_ifn_score_by_condition.png", dpi=150)
    plt.close()

    sc.pl.umap(adata, color=["condition_group"], show=False, save=False)
    plt.savefig(figures_dir / "scanpy_umap_by_condition.png", bbox_inches="tight", dpi=150)
    plt.close("all")

    return figures_dir


def main():
    args = parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    marker_sets = sanitize_markers(PBMC_MARKERS)
    resolutions = [float(x.strip()) for x in args.cluster_resolutions.split(",") if x.strip()]
    doublets = load_doublets(args.doublets)

    manifest_rows = load_manifest(args.manifest)
    adatas = [read_sample(row, doublets) for row in manifest_rows]
    adata = ad.concat(adatas, join="outer", merge="same") if len(adatas) > 1 else adatas[0]

    annotate_mito(adata, args.species)
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True)
    sc.pp.filter_cells(adata, min_genes=args.min_genes)
    sc.pp.filter_genes(adata, min_cells=args.min_cells)
    adata = adata[adata.obs["pct_counts_mt"] < args.max_mt_pct].copy()

    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.raw = adata.copy()
    sc.pp.highly_variable_genes(adata, n_top_genes=args.n_top_genes, subset=True)
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata)
    sc.pp.neighbors(adata, n_pcs=args.dims)
    sc.tl.umap(adata)
    sc.tl.leiden(adata, resolution=args.resolution)
    sc.tl.score_genes(adata, list(IFN_SIGNATURE & set(adata.var_names)), score_name="ifn_score", use_raw=True)

    cluster_resolution_path = outdir / "scanpy_cluster_resolutions.csv"
    write_cluster_resolution_summary(adata, resolutions, cluster_resolution_path)

    sc.pl.umap(adata, color=["sample_id", "leiden", "ifn_score"], show=False, save=False)
    umap_path = outdir / "scanpy_umap.png"
    plt.savefig(umap_path, bbox_inches="tight", dpi=150)
    plt.close("all")

    h5ad_path = outdir / "scanpy_processed.h5ad"
    adata.write_h5ad(h5ad_path)
    markers_path = outdir / "scanpy_cluster_markers.csv"
    annotations_path = outdir / "scanpy_cluster_annotations.csv"
    assignments_path = outdir / "scanpy_cell_assignments.csv"
    de_path = outdir / "scanpy_condition_de.csv"
    write_cluster_markers(adata, markers_path)
    annotation_df = annotate_clusters(adata, marker_sets, annotations_path)
    assignments_df = write_cell_assignments(adata, annotation_df, assignments_path)
    de_results = write_condition_de(adata, assignments_df, de_path)
    figures_dir = write_summary_figures(adata, assignments_df, outdir)

    cluster_counts = adata.obs["leiden"].value_counts().sort_index().to_dict()
    summary = {
        "framework": "scanpy",
        "n_samples": len(manifest_rows),
        "n_cells": int(adata.n_obs),
        "n_genes": int(adata.n_vars),
        "n_clusters": len(cluster_counts),
        "clusters": cluster_counts,
        "artifacts": {
            "h5ad": str(h5ad_path),
            "umap_png": str(umap_path),
            "cluster_markers_csv": str(markers_path),
            "cluster_annotations_csv": str(annotations_path),
            "cell_assignments_csv": str(assignments_path),
            "condition_de_csv": str(de_path),
            "cluster_resolutions_csv": str(cluster_resolution_path),
            "figures_dir": str(figures_dir),
        },
        "cluster_annotations": annotation_df.to_dict(orient="records"),
        "de_cell_types": sorted({row["cell_type"] for row in de_results}),
        "mean_ifn_score": float(np.mean(adata.obs["ifn_score"])),
        "parameters": {
            "species": args.species,
            "min_genes": args.min_genes,
            "min_cells": args.min_cells,
            "max_mt_pct": args.max_mt_pct,
            "n_top_genes": args.n_top_genes,
            "dims": args.dims,
            "resolution": args.resolution,
            "cluster_resolutions": resolutions,
        },
    }

    with Path(args.metrics).open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["metric", "value"])
        writer.writerow(["framework", "scanpy"])
        writer.writerow(["n_samples", len(manifest_rows)])
        writer.writerow(["n_cells", int(adata.n_obs)])
        writer.writerow(["n_genes", int(adata.n_vars)])
        writer.writerow(["n_clusters", len(cluster_counts)])
        writer.writerow(["mean_ifn_score", float(np.mean(adata.obs["ifn_score"]))])

    with open(args.summary, "w") as handle:
        json.dump(summary, handle, indent=2)


if __name__ == "__main__":
    main()
