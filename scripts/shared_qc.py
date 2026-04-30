#!/usr/bin/env python3

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import numpy as np
import pandas as pd
import scanpy as sc
import scrublet as scr
from matplotlib import pyplot as plt


def parse_args():
    parser = argparse.ArgumentParser(description="Run shared QC and doublet detection.")
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--sample-qc", required=True)
    parser.add_argument("--cell-qc", required=True)
    parser.add_argument("--doublets", required=True)
    parser.add_argument("--figdir", required=True)
    parser.add_argument("--species", default="human")
    return parser.parse_args()


def load_manifest(path):
    with open(path) as handle:
        return list(csv.DictReader(handle))


def annotate_mito(adata, species):
    if species.lower() == "mouse":
        adata.var["mt"] = adata.var_names.str.startswith("mt-")
    else:
        adata.var["mt"] = adata.var_names.str.startswith("MT-")


def main():
    args = parse_args()
    manifest = load_manifest(args.manifest)
    figdir = Path(args.figdir)
    figdir.mkdir(parents=True, exist_ok=True)
    sample_rows = []
    cell_rows = []
    doublet_rows = []

    for row in manifest:
        sample_id = row["sample_id"]
        adata = sc.read_10x_mtx(row["matrix_dir"], var_names="gene_symbols", cache=False)
        adata.var_names_make_unique()
        annotate_mito(adata, args.species)
        sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True)

        scrub = scr.Scrublet(adata.X)
        scores, predicted = scrub.scrub_doublets(verbose=False)

        barcodes = adata.obs_names.astype(str)
        for barcode, total_counts, n_genes, mt_pct, score, is_doublet in zip(
            barcodes,
            adata.obs["total_counts"].to_numpy(),
            adata.obs["n_genes_by_counts"].to_numpy(),
            adata.obs["pct_counts_mt"].to_numpy(),
            scores,
            predicted,
        ):
            cell_id = f"{sample_id}:{barcode}"
            cell_rows.append(
                {
                    "cell_id": cell_id,
                    "sample_id": sample_id,
                    "barcode": barcode,
                    "total_counts": float(total_counts),
                    "n_genes_by_counts": float(n_genes),
                    "pct_counts_mt": float(mt_pct),
                    "doublet_score": float(score),
                    "predicted_doublet": bool(is_doublet),
                }
            )
            doublet_rows.append(
                {
                    "cell_id": cell_id,
                    "sample_id": sample_id,
                    "barcode": barcode,
                    "doublet_score": float(score),
                    "predicted_doublet": bool(is_doublet),
                }
            )

        sample_rows.append(
            {
                "sample_id": sample_id,
                "condition": row.get("condition", "unknown"),
                "donor_group": row.get("donor_group", "unknown"),
                "n_cells_input": int(adata.n_obs),
                "median_counts": float(np.median(adata.obs["total_counts"])),
                "median_genes": float(np.median(adata.obs["n_genes_by_counts"])),
                "median_pct_mt": float(np.median(adata.obs["pct_counts_mt"])),
                "predicted_doublets": int(np.sum(predicted)),
                "predicted_doublet_fraction": float(np.mean(predicted)),
            }
        )

    pd.DataFrame(sample_rows).to_csv(args.sample_qc, index=False)
    cell_df = pd.DataFrame(cell_rows)
    doublet_df = pd.DataFrame(doublet_rows)
    cell_df.to_csv(args.cell_qc, index=False)
    doublet_df.to_csv(args.doublets, index=False)

    sample_df = pd.DataFrame(sample_rows)

    plt.figure(figsize=(8, 4))
    plt.bar(sample_df["sample_id"], sample_df["n_cells_input"], color="#457b9d")
    plt.xticks(rotation=45, ha="right")
    plt.ylabel("Input cells")
    plt.title("Cells per sample")
    plt.tight_layout()
    plt.savefig(figdir / "sample_cell_counts.png", dpi=150)
    plt.close()

    fig, axes = plt.subplots(1, 3, figsize=(15, 4))
    axes[0].hist(cell_df["n_genes_by_counts"], bins=50, color="#2a9d8f")
    axes[0].set_title("Genes per cell")
    axes[0].set_xlabel("n_genes_by_counts")
    axes[1].hist(cell_df["total_counts"], bins=50, color="#f4a261")
    axes[1].set_title("Counts per cell")
    axes[1].set_xlabel("total_counts")
    axes[2].hist(cell_df["pct_counts_mt"], bins=50, color="#e76f51")
    axes[2].set_title("Mitochondrial %")
    axes[2].set_xlabel("pct_counts_mt")
    plt.tight_layout()
    plt.savefig(figdir / "qc_metric_histograms.png", dpi=150)
    plt.close()

    plt.figure(figsize=(8, 4))
    plt.hist(doublet_df["doublet_score"], bins=50, color="#6d597a")
    plt.xlabel("Doublet score")
    plt.ylabel("Cells")
    plt.title("Scrublet doublet score distribution")
    plt.tight_layout()
    plt.savefig(figdir / "doublet_score_histogram.png", dpi=150)
    plt.close()


if __name__ == "__main__":
    main()
