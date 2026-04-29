process BUILD_REPORT {
    tag "report"

    input:
    path comparison_csv
    path comparison_md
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
      --scanpy "${scanpy_summary}" \
      --seurat "${seurat_summary}" \
      --output summary_report.md
    """
}
