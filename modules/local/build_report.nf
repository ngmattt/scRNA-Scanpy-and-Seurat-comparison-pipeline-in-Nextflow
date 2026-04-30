process BUILD_REPORT {
    tag "report"

    input:
    path comparison_csv
    path comparison_md
    path cluster_correspondence_csv
    path condition_de_overlap_csv
    path composition_csv
    path pseudobulk_feasibility_csv
    path signature_overlap_csv
    path sample_qc_csv
    path scanpy_summary
    path seurat_summary
    path report_script

    output:
    path "summary_report.md", emit: report_md

    script:
    """
    python3 "${report_script}" \
      --title "${params.report_title}" \
      --comparison-csv "${comparison_csv}" \
      --comparison-md "${comparison_md}" \
      --cluster-correspondence-csv "${cluster_correspondence_csv}" \
      --condition-de-overlap-csv "${condition_de_overlap_csv}" \
      --composition-csv "${composition_csv}" \
      --pseudobulk-feasibility-csv "${pseudobulk_feasibility_csv}" \
      --signature-overlap-csv "${signature_overlap_csv}" \
      --sample-qc-csv "${sample_qc_csv}" \
      --scanpy "${scanpy_summary}" \
      --seurat "${seurat_summary}" \
      --output summary_report.md
    """
}
