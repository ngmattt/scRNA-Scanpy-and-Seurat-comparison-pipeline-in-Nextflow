#!/usr/bin/env python3

import argparse
import csv
import gzip
import shutil
import tarfile
from pathlib import Path


SAMPLES = [
    {
        "sample_id": "GSM2560245_A",
        "archive_matrix": "GSM2560245_A.mat.gz",
        "archive_barcodes": "GSM2560245_barcodes.tsv.gz",
        "gene_batch": "batch1",
        "condition": "unstimulated",
        "donor_group": "batch1",
    },
    {
        "sample_id": "GSM2560246_B",
        "archive_matrix": "GSM2560246_B.mat.gz",
        "archive_barcodes": "GSM2560246_barcodes.tsv.gz",
        "gene_batch": "batch1",
        "condition": "unstimulated",
        "donor_group": "batch1",
    },
    {
        "sample_id": "GSM2560247_C",
        "archive_matrix": "GSM2560247_C.mat.gz",
        "archive_barcodes": "GSM2560247_barcodes.tsv.gz",
        "gene_batch": "batch1",
        "condition": "unstimulated",
        "donor_group": "batch1",
    },
    {
        "sample_id": "GSM2560248_2_1",
        "archive_matrix": "GSM2560248_2.1.mtx.gz",
        "archive_barcodes": "GSM2560248_barcodes.tsv.gz",
        "gene_batch": "batch2",
        "condition": "control",
        "donor_group": "batch2",
    },
    {
        "sample_id": "GSM2560249_2_2",
        "archive_matrix": "GSM2560249_2.2.mtx.gz",
        "archive_barcodes": "GSM2560249_barcodes.tsv.gz",
        "gene_batch": "batch2",
        "condition": "ifn_beta",
        "donor_group": "batch2",
    },
]


def parse_args():
    parser = argparse.ArgumentParser(description="Prepare GEO GSE96583 as 10x-style directories.")
    parser.add_argument("--raw-tar", required=True)
    parser.add_argument("--batch1-genes", required=True)
    parser.add_argument("--batch2-genes", required=True)
    parser.add_argument("--output-manifest", required=True)
    parser.add_argument("--output-root", required=True)
    return parser.parse_args()


def copy_from_tar(tar, member_name, destination):
    extracted = tar.extractfile(member_name)
    if extracted is None:
        raise FileNotFoundError(f"Missing archive member: {member_name}")
    with destination.open("wb") as handle:
        shutil.copyfileobj(extracted, handle)


def build_features_file(genes_gz, features_tsv_gz):
    with gzip.open(genes_gz, "rt") as src, gzip.open(features_tsv_gz, "wt") as dst:
        for line in src:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            gene_id, gene_name = parts[0], parts[1]
            dst.write(f"{gene_id}\t{gene_name}\tGene Expression\n")


def main():
    args = parse_args()
    output_root = Path(args.output_root)
    output_root.mkdir(parents=True, exist_ok=True)

    gene_batches = {
        "batch1": Path(args.batch1_genes),
        "batch2": Path(args.batch2_genes),
    }

    with tarfile.open(args.raw_tar, "r") as tar:
        for sample in SAMPLES:
            sample_dir = output_root / sample["sample_id"] / "filtered_feature_bc_matrix"
            sample_dir.mkdir(parents=True, exist_ok=True)

            matrix_dest = sample_dir / "matrix.mtx.gz"
            barcodes_dest = sample_dir / "barcodes.tsv.gz"
            features_dest = sample_dir / "features.tsv.gz"

            copy_from_tar(tar, sample["archive_matrix"], matrix_dest)
            copy_from_tar(tar, sample["archive_barcodes"], barcodes_dest)
            build_features_file(gene_batches[sample["gene_batch"]], features_dest)

    output_manifest = Path(args.output_manifest)
    fieldnames = ["sample_id", "matrix_dir", "condition", "donor_group", "citation"]
    with output_manifest.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for sample in SAMPLES:
            row = {
                "sample_id": sample["sample_id"],
                "matrix_dir": str(output_root / sample["sample_id"] / "filtered_feature_bc_matrix"),
                "condition": sample["condition"],
                "donor_group": sample["donor_group"],
                "citation": "Kang et al. 2018 Nat Biotechnol doi:10.1038/nbt.4042",
            }
            writer.writerow(row)


if __name__ == "__main__":
    main()
