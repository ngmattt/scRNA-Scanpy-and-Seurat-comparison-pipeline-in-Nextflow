process RUN_SCANPY {
    tag "scanpy"

    input:
    path manifest
    path prepared_10x
    path scanpy_script

    output:
    path "scanpy_summary.json", emit: summary_json
    path "scanpy_metrics.csv", emit: metrics_csv
    path "scanpy_outputs", emit: artifacts

    script:
    """
    python3 "${scanpy_script}" \
      --manifest "${manifest}" \
      --outdir scanpy_outputs \
      --summary scanpy_summary.json \
      --metrics scanpy_metrics.csv \
      --species "${params.species}" \
      --min-genes ${params.min_genes} \
      --min-cells ${params.min_cells} \
      --max-mt-pct ${params.max_mt_pct} \
      --n-top-genes ${params.n_top_genes} \
      --dims ${params.dims} \
      --resolution ${params.leiden_resolution}
    """
}
