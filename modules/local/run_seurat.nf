process RUN_SEURAT {
    tag "seurat"

    input:
    path manifest
    path prepared_10x
    path doublet_calls
    path seurat_script

    output:
    path "seurat_summary.json", emit: summary_json
    path "seurat_metrics.csv", emit: metrics_csv
    path "seurat_outputs/seurat_cell_assignments.csv", emit: cell_assignments_csv
    path "seurat_outputs/seurat_condition_de.csv", emit: condition_de_csv
    path "seurat_outputs/seurat_cluster_resolutions.csv", emit: cluster_resolution_csv
    path "seurat_outputs", emit: artifacts

    script:
    """
    Rscript "${seurat_script}" \
      --manifest "${manifest}" \
      --doublets "${doublet_calls}" \
      --outdir seurat_outputs \
      --summary seurat_summary.json \
      --metrics seurat_metrics.csv \
      --species "${params.species}" \
      --min-genes ${params.min_genes} \
      --min-cells ${params.min_cells} \
      --max-mt-pct ${params.max_mt_pct} \
      --n-top-genes ${params.n_top_genes} \
      --dims ${params.dims} \
      --resolution ${params.leiden_resolution} \
      --cluster-resolutions "${params.cluster_resolutions}"
    """
}
