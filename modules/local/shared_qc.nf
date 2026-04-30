process SHARED_QC {
    tag "shared_qc"

    input:
    path manifest
    path prepared_10x
    path qc_script

    output:
    path "sample_qc_summary.csv", emit: sample_qc_csv
    path "cell_qc_metrics.csv", emit: cell_qc_csv
    path "doublet_calls.csv", emit: doublet_calls_csv
    path "qc_figures", emit: qc_figures

    script:
    """
    python3 "${qc_script}" \
      --manifest "${manifest}" \
      --sample-qc sample_qc_summary.csv \
      --cell-qc cell_qc_metrics.csv \
      --doublets doublet_calls.csv \
      --figdir qc_figures \
      --species "${params.species}"
    """
}
