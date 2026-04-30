process RUN_SCANPY {
    tag "scanpy"

    input:
    path manifest
    path prepared_10x
    path doublet_calls
    path scanpy_script

    output:
    path "scanpy_summary.json", emit: summary_json
    path "scanpy_metrics.csv", emit: metrics_csv
    path "scanpy_outputs/scanpy_cell_assignments.csv", emit: cell_assignments_csv
    path "scanpy_outputs/scanpy_condition_de.csv", emit: condition_de_csv
    path "scanpy_outputs/scanpy_cluster_resolutions.csv", emit: cluster_resolution_csv
    path "scanpy_outputs", emit: artifacts

    script:
    """
    python3 "${scanpy_script}" \
      --manifest "${manifest}" \
      --doublets "${doublet_calls}" \
      --outdir scanpy_outputs \
      --summary scanpy_summary.json \
      --metrics scanpy_metrics.csv \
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
