#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(optparse)
  library(jsonlite)
  library(Seurat)
  library(ggplot2)
})

pbmc_markers <- list(
  CD4_T = c("IL7R", "LTB", "IL32", "MALAT1"),
  CD8_T = c("NKG7", "CCL5", "GZMK", "TRAC", "IL32"),
  NK = c("NKG7", "GNLY", "PRF1", "FCER1G", "TYROBP"),
  B_cell = c("MS4A1", "CD79A", "CD79B", "HLA-DRA", "CD74"),
  Plasma = c("JCHAIN", "MZB1", "SDC1", "XBP1"),
  CD14_Mono = c("LYZ", "S100A8", "S100A9", "CTSS", "FCN1"),
  FCGR3A_Mono = c("FCGR3A", "LST1", "IFITM3", "SAT1", "TYMP"),
  Dendritic = c("FCER1A", "CST3", "HLA-DPA1", "CLEC10A"),
  Platelet = c("PPBP", "PF4", "NRGN", "GNG11"),
  Proliferating = c("MKI67", "TOP2A", "STMN1", "TYMS")
)

option_list <- list(
  make_option("--manifest", type = "character"),
  make_option("--outdir", type = "character"),
  make_option("--summary", type = "character"),
  make_option("--metrics", type = "character"),
  make_option("--species", type = "character", default = "human"),
  make_option("--min-genes", type = "integer", default = 200),
  make_option("--min-cells", type = "integer", default = 3),
  make_option("--max-mt-pct", type = "double", default = 20),
  make_option("--n-top-genes", type = "integer", default = 2000),
  make_option("--dims", type = "integer", default = 30),
  make_option("--resolution", type = "double", default = 0.8)
)

opt <- parse_args(OptionParser(option_list = option_list))

dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)

manifest <- read.csv(opt$manifest, stringsAsFactors = FALSE)
required_cols <- c("sample_id", "matrix_dir")
missing_cols <- setdiff(required_cols, colnames(manifest))
if (length(missing_cols) > 0) {
  stop(sprintf("Manifest missing required columns: %s", paste(missing_cols, collapse = ", ")))
}

objects <- lapply(seq_len(nrow(manifest)), function(i) {
  sample_id <- manifest$sample_id[[i]]
  matrix_dir <- manifest$matrix_dir[[i]]
  counts <- Read10X(data.dir = matrix_dir)
  object <- CreateSeuratObject(
    counts = counts,
    project = sample_id,
    min.cells = opt$`min-cells`,
    min.features = opt$`min-genes`
  )
  object$sample_id <- sample_id
  object
})

combined <- if (length(objects) == 1) {
  objects[[1]]
} else {
  merge(objects[[1]], y = objects[-1], add.cell.ids = manifest$sample_id)
}

pattern <- if (tolower(opt$species) == "mouse") "^mt-" else "^MT-"
combined[["percent.mt"]] <- PercentageFeatureSet(combined, pattern = pattern)
combined <- subset(combined, subset = percent.mt < opt$`max-mt-pct`)

combined <- NormalizeData(combined)
combined <- FindVariableFeatures(combined, nfeatures = opt$`n-top-genes`)
combined <- ScaleData(combined)
combined <- RunPCA(combined, verbose = FALSE)
combined <- FindNeighbors(combined, dims = seq_len(opt$dims), verbose = FALSE)
combined <- FindClusters(combined, resolution = opt$resolution, verbose = FALSE)
combined <- RunUMAP(combined, dims = seq_len(opt$dims), verbose = FALSE)

all_markers <- FindAllMarkers(
  combined,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25,
  verbose = FALSE
)
top_markers <- do.call(
  rbind,
  lapply(split(all_markers, all_markers$cluster), function(df) head(df[order(-df$avg_log2FC), ], 10))
)

avg_expr <- AverageExpression(combined, assays = "RNA", slot = "data", verbose = FALSE)$RNA
clusters <- colnames(avg_expr)
annotation_rows <- lapply(clusters, function(cluster_id) {
  scores <- sapply(pbmc_markers, function(genes) {
    present <- intersect(genes, rownames(avg_expr))
    if (length(present) == 0) {
      return(NA_real_)
    }
    mean(avg_expr[present, cluster_id])
  })
  scores <- scores[!is.na(scores)]
  predicted <- if (length(scores) == 0) "Unknown" else names(which.max(scores))
  supporting <- intersect(pbmc_markers[[predicted]], rownames(avg_expr))
  data.frame(
    cluster = cluster_id,
    predicted_cell_type = predicted,
    score = if (length(scores) == 0) 0 else unname(max(scores)),
    supporting_markers = paste(supporting, collapse = ","),
    stringsAsFactors = FALSE
  )
})
annotation_df <- do.call(rbind, annotation_rows)

umap_path <- file.path(opt$outdir, "seurat_umap.png")
png(umap_path, width = 1800, height = 1200, res = 180)
print(DimPlot(combined, reduction = "umap", group.by = "seurat_clusters"))
dev.off()

rds_path <- file.path(opt$outdir, "seurat_processed.rds")
saveRDS(combined, file = rds_path)
markers_path <- file.path(opt$outdir, "seurat_cluster_markers.csv")
annotations_path <- file.path(opt$outdir, "seurat_cluster_annotations.csv")
write.csv(top_markers, file = markers_path, row.names = FALSE, quote = TRUE)
write.csv(annotation_df, file = annotations_path, row.names = FALSE, quote = TRUE)

cluster_sizes <- table(Idents(combined))
cluster_list <- as.list(as.integer(cluster_sizes))
names(cluster_list) <- names(cluster_sizes)

summary <- list(
  framework = "seurat",
  n_samples = nrow(manifest),
  n_cells = ncol(combined),
  n_genes = nrow(combined),
  n_clusters = length(cluster_list),
  clusters = cluster_list,
  artifacts = list(
    rds = rds_path,
    umap_png = umap_path,
    cluster_markers_csv = markers_path,
    cluster_annotations_csv = annotations_path
  ),
  cluster_annotations = annotation_df,
  parameters = list(
    species = opt$species,
    min_genes = opt$`min-genes`,
    min_cells = opt$`min-cells`,
    max_mt_pct = opt$`max-mt-pct`,
    n_top_genes = opt$`n-top-genes`,
    dims = opt$dims,
    resolution = opt$resolution
  )
)

write.csv(
  data.frame(
    metric = c("framework", "n_samples", "n_cells", "n_genes", "n_clusters"),
    value = c("seurat", nrow(manifest), ncol(combined), nrow(combined), length(cluster_list))
  ),
  file = opt$metrics,
  row.names = FALSE,
  quote = TRUE
)

write_json(summary, path = opt$summary, auto_unbox = TRUE, pretty = TRUE)
