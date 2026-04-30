# scRNA Nextflow Comparison Pipeline

This repository contains a reproducible single-cell RNA-seq analysis pipeline built in Nextflow. It uses the same published dataset as input for both Scanpy and Seurat so researchers can compare preprocessing, clustering, annotation, differential-expression signals, and downstream biological interpretation across the two frameworks in one workflow.

This project is a starter scaffold for a full single-cell RNA-seq workflow in Nextflow, with Scanpy and Seurat run in parallel on the same inputs so you can compare the two ecosystems directly.

The default dataset in this workspace is **GSE96583**, a public PBMC scRNA-seq study from:

Kang, H. M., Subramaniam, M., Targ, S. et al. *Multiplexed droplet single-cell RNA-sequencing using natural genetic variation*. Nature Biotechnology 36, 89-94 (2018). [https://doi.org/10.1038/nbt.4042](https://doi.org/10.1038/nbt.4042)

## What the pipeline does

1. Converts the GEO `GSE96583_RAW.tar` release into per-sample 10x-style directories.
2. Validates a sample manifest that points to those prepared matrix directories.
3. Runs shared sample-level QC and doublet detection before framework-specific analysis.
4. Runs matched Scanpy and Seurat workflows with normalization, HVG selection, PCA, graph clustering, UMAP, marker discovery, and heuristic PBMC annotation.
5. Compares cluster correspondence, condition-specific differential expression overlap, cell type composition, interferon-signature recovery, and pseudobulk feasibility.
6. Produces a side-by-side summary report.

## Project layout

```text
.
├── assets/
│   └── samplesheet.csv
├── scripts/
│   ├── build_report.py
│   ├── compare_frameworks.py
│   ├── prep_gse96583.py
│   ├── run_scanpy.py
│   ├── run_seurat.R
│   └── validate_manifest.py
├── envs/
│   ├── report.yml
│   ├── scanpy.yml
│   └── seurat.yml
├── main.nf
├── modules/
│   └── local/
│       ├── build_report.nf
│       ├── compare_frameworks.nf
│       ├── prep_gse96583.nf
│       ├── run_scanpy.nf
│       ├── run_seurat.nf
│       └── validate_manifest.nf
└── nextflow.config
```

## Expected input

The default manifest template is [assets/samplesheet.csv](/Users/matthewng/Bioinformatics%20Spring%202026/scRNA_Nextflow/assets/samplesheet.csv). For the included GSE96583 dataset, the pipeline automatically fills the matrix paths after preparing the GEO archive.

The dataset files expected by default are:

- [GSE96583_RAW.tar](/Users/matthewng/Bioinformatics%20Spring%202026/scRNA_Nextflow/GSE96583_RAW.tar)
- [GSE96583_batch1.genes.tsv.gz](/Users/matthewng/Bioinformatics%20Spring%202026/scRNA_Nextflow/GSE96583_batch1.genes.tsv.gz)
- [GSE96583_batch2.genes.tsv.gz](/Users/matthewng/Bioinformatics%20Spring%202026/scRNA_Nextflow/GSE96583_batch2.genes.tsv.gz)

Each manifest row includes:

- `sample_id`: unique identifier for the sample
- `matrix_dir`: absolute path to a 10x `filtered_feature_bc_matrix` directory
- `condition`, `donor_group`, and citation metadata for downstream comparisons

## Run the pipeline with Docker

Install Docker Desktop for macOS and make sure Docker is running. Then build the local images from this repository:

```bash
chmod +x build_docker_images.sh
./build_docker_images.sh
```

Run the workflow with the Docker profile:

```bash
./nextflow run main.nf -profile docker,standard --outdir results
```

## Run the pipeline with Conda

If you prefer Conda later, the original environment files are still available:

```bash
./nextflow run main.nf -profile conda,standard --outdir results
```

## Current workflow coverage

- Input preparation and manifest validation
- Shared QC and doublet detection
- Standard Scanpy and Seurat clustering workflows
- Marker genes and first-pass cell type annotation
- Cluster correspondence across frameworks
- Exploratory control-vs-IFN-beta DE within predicted cell types
- Cell type composition summaries
- Interferon-signature recovery summaries
- Pseudobulk feasibility reporting for replicate-aware downstream inference
- Automatic figure generation for QC, framework-specific diagnostics, and comparison outputs

## Notes

- The current scaffold now converts the downloaded GEO files into 10x-style directories before analysis.
- The shared QC stage improves fairness of the Scanpy-vs-Seurat comparison by applying the same doublet calls to both branches.
- The Scanpy and Seurat scripts use matched baseline workflows so you can compare defaults before adding more advanced methods.
- The Docker profile expects three local images named `scrna-nextflow-scanpy:0.1.0`, `scrna-nextflow-seurat:0.1.0`, and `scrna-nextflow-report:0.1.0`.
- The helper scripts live in `scripts/` instead of Nextflow's special `bin/` directory because this workspace path contains spaces and containerized runs handle that more reliably.
- Because this dataset has limited independent condition replicates, the pipeline reports pseudobulk feasibility explicitly instead of over-claiming formal replicate-aware DE where the study design is insufficient.
