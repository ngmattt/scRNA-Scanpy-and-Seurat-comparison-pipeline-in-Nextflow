nextflow.enable.dsl = 2

include { PREP_GSE96583 } from './modules/local/prep_gse96583'
include { VALIDATE_MANIFEST } from './modules/local/validate_manifest'
include { SHARED_QC } from './modules/local/shared_qc'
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
    qc_script_ch = Channel.value(file("${projectDir}/scripts/shared_qc.py"))

    prepared_dataset = PREP_GSE96583(raw_tar_ch, batch1_genes_ch, batch2_genes_ch, manifest_template_ch)
    validated_manifest = VALIDATE_MANIFEST(prepared_dataset.prepared_manifest)
    qc_outputs = SHARED_QC(
        validated_manifest.validated_manifest,
        prepared_dataset.prepared_10x,
        qc_script_ch
    )
    scanpy_outputs = RUN_SCANPY(
        validated_manifest.validated_manifest,
        prepared_dataset.prepared_10x,
        qc_outputs.doublet_calls_csv,
        scanpy_script_ch
    )
    seurat_outputs = RUN_SEURAT(
        validated_manifest.validated_manifest,
        prepared_dataset.prepared_10x,
        qc_outputs.doublet_calls_csv,
        seurat_script_ch
    )

    comparison_outputs = COMPARE_FRAMEWORKS(
        validated_manifest.validated_manifest,
        qc_outputs.sample_qc_csv,
        scanpy_outputs.summary_json,
        seurat_outputs.summary_json,
        scanpy_outputs.cell_assignments_csv,
        seurat_outputs.cell_assignments_csv,
        scanpy_outputs.condition_de_csv,
        seurat_outputs.condition_de_csv,
        scanpy_outputs.cluster_resolution_csv,
        seurat_outputs.cluster_resolution_csv,
        compare_script_ch
    )

    BUILD_REPORT(
        comparison_outputs.comparison_csv,
        comparison_outputs.comparison_md,
        comparison_outputs.cluster_correspondence_csv,
        comparison_outputs.condition_de_overlap_csv,
        comparison_outputs.composition_csv,
        comparison_outputs.pseudobulk_feasibility_csv,
        comparison_outputs.signature_overlap_csv,
        qc_outputs.sample_qc_csv,
        scanpy_outputs.summary_json,
        seurat_outputs.summary_json,
        report_script_ch
    )
}
