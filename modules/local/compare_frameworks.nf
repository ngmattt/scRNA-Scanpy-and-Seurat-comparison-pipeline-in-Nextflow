process COMPARE_FRAMEWORKS {
    tag "framework_comparison"

    input:
    path manifest
    path sample_qc
    path scanpy_summary
    path seurat_summary
    path scanpy_assignments
    path seurat_assignments
    path scanpy_condition_de
    path seurat_condition_de
    path scanpy_cluster_resolutions
    path seurat_cluster_resolutions
    path compare_script

    output:
    path "framework_comparison.csv", emit: comparison_csv
    path "framework_comparison.md", emit: comparison_md
    path "cluster_correspondence.csv", emit: cluster_correspondence_csv
    path "condition_de_overlap.csv", emit: condition_de_overlap_csv
    path "cell_type_composition.csv", emit: composition_csv
    path "pseudobulk_feasibility.csv", emit: pseudobulk_feasibility_csv
    path "signature_overlap.csv", emit: signature_overlap_csv
    path "comparison_figures", emit: comparison_figures

    script:
    """
    python3 "${compare_script}" \
      --manifest "${manifest}" \
      --sample-qc "${sample_qc}" \
      --scanpy "${scanpy_summary}" \
      --seurat "${seurat_summary}" \
      --scanpy-assignments "${scanpy_assignments}" \
      --seurat-assignments "${seurat_assignments}" \
      --scanpy-condition-de "${scanpy_condition_de}" \
      --seurat-condition-de "${seurat_condition_de}" \
      --scanpy-cluster-resolutions "${scanpy_cluster_resolutions}" \
      --seurat-cluster-resolutions "${seurat_cluster_resolutions}" \
      --output-csv framework_comparison.csv \
      --output-md framework_comparison.md \
      --cluster-correspondence-csv cluster_correspondence.csv \
      --condition-de-overlap-csv condition_de_overlap.csv \
      --composition-csv cell_type_composition.csv \
      --pseudobulk-feasibility-csv pseudobulk_feasibility.csv \
      --signature-overlap-csv signature_overlap.csv \
      --figdir comparison_figures
    """
}
