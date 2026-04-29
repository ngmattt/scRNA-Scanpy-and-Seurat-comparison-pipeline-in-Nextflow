process PREP_GSE96583 {
    tag "prepare_gse96583"

    input:
    path raw_tar
    path batch1_genes
    path batch2_genes
    path manifest_template

    output:
    path "prepared_manifest.csv", emit: prepared_manifest
    path "prepared_10x", emit: prepared_10x

    script:
    """
    python3 "${projectDir}/scripts/prep_gse96583.py" \
      --raw-tar "${raw_tar}" \
      --batch1-genes "${batch1_genes}" \
      --batch2-genes "${batch2_genes}" \
      --output-manifest prepared_manifest.csv \
      --output-root prepared_10x
    """
}
