process VALIDATE_MANIFEST {
    tag "validate_manifest"

    input:
    path manifest

    output:
    path "validated_manifest.csv", emit: validated_manifest
    path "manifest_preview.tsv", emit: preview

    script:
    """
    python3 "${projectDir}/scripts/validate_manifest.py" \
      --input "${manifest}" \
      --output validated_manifest.csv \
      --preview manifest_preview.tsv \
      --sample-column "${params.sample_column}" \
      --matrix-column "${params.matrix_column}"
    """
}
