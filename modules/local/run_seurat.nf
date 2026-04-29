process RUN_SEURAT {
    tag "seurat"

    input:
    path manifest
    path prepared_10x
    path seurat_script

    output:
    path "seurat_summary.json", emit: summary_json
    path "seurat_metrics.csv", emit: metrics_csv
    path "seurat_outputs", emit: artifacts

    script:
    """
    Rscript "${seurat_script}" \
      --manifest "${manifest}" \
      --outdir seurat_outputs \
      --summary seurat_summary.json \
      --metrics seurat_metrics.csv \
      --species "${params.species}" \
      --min-genes ${params.min_genes} \
      --min-cells ${params.min_cells} \
      --max-mt-pct ${params.max_mt_pct} \
      --n-top-genes ${params.n_top_genes} \
      --dims ${params.dims} \
      --resolution ${params.leiden_resolution}
    """
}
