nextflow.enable.dsl = 2

include { PREP_GSE96583 } from './modules/local/prep_gse96583'
include { VALIDATE_MANIFEST } from './modules/local/validate_manifest'
include { RUN_SCANPY } from './modules/local/run_scanpy'
include { RUN_SEURAT } from './modules/local/run_seurat'
include { COMPARE_FRAMEWORKS } from './modules/local/compare_frameworks'
include { BUILD_REPORT } from './modules/local/build_report'

workflow {
    raw_tar_ch = Channel.fromPath(params.gse96583_raw_tar, checkIfExists: true)
    batch1_genes_ch = Channel.fromPath(params.gse96583_batch1_genes, checkIfExists: true)
    batch2_genes_ch = Channel.fromPath(params.gse96583_batch2_genes, checkIfExists: true)
    manifest_template_ch = Channel.fromPath(params.input_manifest, checkIfExists: true)
    scanpy_script_ch = Channel.value(file("${projectDir}/scripts/run_scanpy.py"))
    seurat_script_ch = Channel.value(file("${projectDir}/scripts/run_seurat.R"))
    compare_script_ch = Channel.value(file("${projectDir}/scripts/compare_frameworks.py"))
    report_script_ch = Channel.value(file("${projectDir}/scripts/build_report.py"))

    prepared_dataset = PREP_GSE96583(raw_tar_ch, batch1_genes_ch, batch2_genes_ch, manifest_template_ch)
    validated_manifest = VALIDATE_MANIFEST(prepared_dataset.prepared_manifest)
    scanpy_outputs = RUN_SCANPY(
        validated_manifest.validated_manifest,
        prepared_dataset.prepared_10x,
        scanpy_script_ch
    )
    seurat_outputs = RUN_SEURAT(
        validated_manifest.validated_manifest,
        prepared_dataset.prepared_10x,
        seurat_script_ch
    )

    comparison_outputs = COMPARE_FRAMEWORKS(
        scanpy_outputs.summary_json,
        seurat_outputs.summary_json,
        compare_script_ch
    )

    BUILD_REPORT(
        comparison_outputs.comparison_csv,
        comparison_outputs.comparison_md,
        scanpy_outputs.summary_json,
        seurat_outputs.summary_json,
        report_script_ch
    )
}
