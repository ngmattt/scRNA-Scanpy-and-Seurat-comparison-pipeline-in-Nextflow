process COMPARE_FRAMEWORKS {
    tag "framework_comparison"

    input:
    path scanpy_summary
    path seurat_summary
    path compare_script

    output:
    path "framework_comparison.csv", emit: comparison_csv
    path "framework_comparison.md", emit: comparison_md

    script:
    """
    python3 "${compare_script}" \
      --scanpy "${scanpy_summary}" \
      --seurat "${seurat_summary}" \
      --output-csv framework_comparison.csv \
      --output-md framework_comparison.md
    """
}
