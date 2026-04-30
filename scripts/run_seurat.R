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

ifn_signature <- c("ISG15", "IFIT1", "IFIT3", "MX1", "IFI6", "IFITM1", "OAS1", "OASL", "STAT1", "IRF7")

normalize_condition <- function(condition) {
  if (condition == "ifn_beta") "stimulated" else "baseline"
}

option_list <- list(
  make_option("--manifest", type = "character"),
  make_option("--doublets", type = "character"),
  make_option("--outdir", type = "character"),
  make_option("--summary", type = "character"),
  make_option("--metrics", type = "character"),
  make_option("--species", type = "character", default = "human"),
  make_option("--min-genes", type = "integer", default = 200),
  make_option("--min-cells", type = "integer", default = 3),
  make_option("--max-mt-pct", type = "double", default = 20),
  make_option("--n-top-genes", type = "integer", default = 2000),
  make_option("--dims", type = "integer", default = 30),
  make_option("--resolution", type = "double", default = 0.8),
  make_option("--cluster-resolutions", type = "character", default = "0.4,0.8,1.2")
)

opt <- parse_args(OptionParser(option_list = option_list))
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
figures_dir <- file.path(opt$outdir, "figures")
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

manifest <- read.csv(opt$manifest, stringsAsFactors = FALSE)
doublets <- read.csv(opt$doublets, stringsAsFactors = FALSE)
doublet_ids <- doublets$cell_id[doublets$predicted_doublet %in% c(TRUE, "TRUE", "True", 1)]

required_cols <- c("sample_id", "matrix_dir")
missing_cols <- setdiff(required_cols, colnames(manifest))
if (length(missing_cols) > 0) {
  stop(sprintf("Manifest missing required columns: %s", paste(missing_cols, collapse = ", ")))
}

objects <- lapply(seq_len(nrow(manifest)), function(i) {
  sample_id <- manifest$sample_id[[i]]
  matrix_dir <- manifest$matrix_dir[[i]]
  counts <- Read10X(data.dir = matrix_dir)
  keep_barcodes <- setdiff(colnames(counts), sub(paste0("^", sample_id, ":"), "", doublet_ids[grepl(paste0("^", sample_id, ":"), doublet_ids)]))
  counts <- counts[, intersect(colnames(counts), keep_barcodes), drop = FALSE]
  colnames(counts) <- paste(sample_id, colnames(counts), sep = ":")
  object <- CreateSeuratObject(
    counts = counts,
    project = sample_id,
    min.cells = opt$`min-cells`,
    min.features = opt$`min-genes`
  )
  object$sample_id <- sample_id
  object$condition <- manifest$condition[[i]]
  object$condition_group <- normalize_condition(manifest$condition[[i]])
  object$donor_group <- manifest$donor_group[[i]]
  object
})

combined <- if (length(objects) == 1) objects[[1]] else merge(objects[[1]], y = objects[-1])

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
combined <- JoinLayers(combined)

signature_genes <- intersect(ifn_signature, rownames(combined))
if (length(signature_genes) > 0) {
  combined <- AddModuleScore(combined, features = list(signature_genes), name = "ifn_signature", assay = "RNA")
  combined$ifn_score <- combined$ifn_signature1
} else {
  combined$ifn_score <- rep(0, ncol(combined))
}

cluster_resolutions <- as.numeric(trimws(strsplit(opt$`cluster-resolutions`, ",")[[1]]))
cluster_resolution_rows <- lapply(cluster_resolutions, function(resolution) {
  key <- paste0("RNA_snn_res.", resolution)
  if (!key %in% colnames(combined[[]])) {
    combined <<- FindClusters(combined, resolution = resolution, verbose = FALSE)
  }
  memberships <- combined[[key]][, 1]
  cluster_sizes <- table(memberships)
  data.frame(
    resolution = resolution,
    n_clusters = length(cluster_sizes),
    largest_cluster = max(cluster_sizes),
    smallest_cluster = min(cluster_sizes),
    stringsAsFactors = FALSE
  )
})
cluster_resolution_df <- do.call(rbind, cluster_resolution_rows)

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
if (is.null(top_markers)) {
  top_markers <- data.frame()
}

avg_expr <- AverageExpression(combined, assays = "RNA", layer = "data", verbose = FALSE)$RNA
clusters <- colnames(avg_expr)
annotation_rows <- lapply(clusters, function(cluster_id) {
  normalized_cluster <- sub("^g(?=\\d)", "", cluster_id, perl = TRUE)
  scores <- sapply(pbmc_markers, function(genes) {
    present <- intersect(genes, rownames(avg_expr))
    if (length(present) == 0) return(NA_real_)
    mean(avg_expr[present, cluster_id])
  })
  scores <- scores[!is.na(scores)]
  predicted <- if (length(scores) == 0) "Unknown" else names(which.max(scores))
  supporting <- intersect(pbmc_markers[[predicted]], rownames(avg_expr))
  data.frame(
    cluster = normalized_cluster,
    predicted_cell_type = predicted,
    score = if (length(scores) == 0) 0 else unname(max(scores)),
    supporting_markers = paste(supporting, collapse = ","),
    stringsAsFactors = FALSE
  )
})
annotation_df <- do.call(rbind, annotation_rows)
cluster_to_label <- setNames(annotation_df$predicted_cell_type, annotation_df$cluster)
predicted_labels <- unname(cluster_to_label[as.character(Idents(combined))])
predicted_labels[is.na(predicted_labels)] <- "Unknown"
combined$predicted_cell_type <- predicted_labels

assignments_df <- data.frame(
  cell_id = colnames(combined),
  sample_id = combined$sample_id,
  condition = combined$condition,
  condition_group = combined$condition_group,
  donor_group = combined$donor_group,
  cluster = as.character(Idents(combined)),
  predicted_cell_type = combined$predicted_cell_type,
  stringsAsFactors = FALSE
)

de_results <- lapply(sort(unique(assignments_df$predicted_cell_type)), function(cell_type) {
  subset_obj <- subset(combined, subset = predicted_cell_type == cell_type)
  group_counts <- table(subset_obj$condition_group)
  baseline_n <- unname(ifelse("baseline" %in% names(group_counts), group_counts[["baseline"]], 0))
  stimulated_n <- unname(ifelse("stimulated" %in% names(group_counts), group_counts[["stimulated"]], 0))
  if (baseline_n < 25 || stimulated_n < 25) return(NULL)
  Idents(subset_obj) <- subset_obj$condition_group
  markers <- FindMarkers(
    subset_obj,
    ident.1 = "stimulated",
    ident.2 = "baseline",
    logfc.threshold = 0.25,
    min.pct = 0.1,
    verbose = FALSE
  )
  markers$gene <- rownames(markers)
  markers$cell_type <- cell_type
  markers$baseline_cells <- baseline_n
  markers$stimulated_cells <- stimulated_n
  markers <- markers[order(-markers$avg_log2FC), , drop = FALSE]
  head(markers, 20)
})
de_df <- do.call(rbind, de_results)
if (is.null(de_df)) {
  de_df <- data.frame(
    gene = character(),
    p_val = numeric(),
    avg_log2FC = numeric(),
    pct.1 = numeric(),
    pct.2 = numeric(),
    p_val_adj = numeric(),
    cell_type = character(),
    baseline_cells = integer(),
    stimulated_cells = integer(),
    stringsAsFactors = FALSE
  )
}

umap_path <- file.path(opt$outdir, "seurat_umap.png")
png(umap_path, width = 1800, height = 1200, res = 180)
print(DimPlot(combined, reduction = "umap", group.by = "seurat_clusters"))
dev.off()

png(file.path(figures_dir, "seurat_umap_by_condition.png"), width = 1800, height = 1200, res = 180)
print(DimPlot(combined, reduction = "umap", group.by = "condition_group"))
dev.off()

cluster_sizes <- table(Idents(combined))
cluster_size_df <- data.frame(cluster = names(cluster_sizes), cells = as.integer(cluster_sizes))
png(file.path(figures_dir, "seurat_cluster_sizes.png"), width = 1800, height = 1200, res = 180)
print(ggplot(cluster_size_df, aes(x = cluster, y = cells)) + geom_col(fill = "#457b9d") + theme_minimal() + labs(title = "Seurat cluster sizes", x = "Cluster", y = "Cells"))
dev.off()

celltype_count_df <- as.data.frame(table(assignments_df$predicted_cell_type), stringsAsFactors = FALSE)
colnames(celltype_count_df) <- c("cell_type", "cells")
png(file.path(figures_dir, "seurat_celltype_counts.png"), width = 1800, height = 1200, res = 180)
print(ggplot(celltype_count_df, aes(x = reorder(cell_type, cells), y = cells)) + geom_col(fill = "#2a9d8f") + coord_flip() + theme_minimal() + labs(title = "Seurat predicted cell types", x = "Cell type", y = "Cells"))
dev.off()

png(file.path(figures_dir, "seurat_ifn_score_by_condition.png"), width = 1800, height = 1200, res = 180)
print(ggplot(data.frame(condition_group = combined$condition_group, ifn_score = combined$ifn_score), aes(x = condition_group, y = ifn_score, fill = condition_group)) + geom_boxplot(outlier.size = 0.4) + theme_minimal() + labs(title = "Seurat IFN score by condition", x = "Condition", y = "IFN module score"))
dev.off()

rds_path <- file.path(opt$outdir, "seurat_processed.rds")
saveRDS(combined, file = rds_path)
markers_path <- file.path(opt$outdir, "seurat_cluster_markers.csv")
annotations_path <- file.path(opt$outdir, "seurat_cluster_annotations.csv")
assignments_path <- file.path(opt$outdir, "seurat_cell_assignments.csv")
de_path <- file.path(opt$outdir, "seurat_condition_de.csv")
cluster_resolution_path <- file.path(opt$outdir, "seurat_cluster_resolutions.csv")
write.csv(top_markers, file = markers_path, row.names = FALSE, quote = TRUE)
write.csv(annotation_df, file = annotations_path, row.names = FALSE, quote = TRUE)
write.csv(assignments_df, file = assignments_path, row.names = FALSE, quote = TRUE)
write.csv(de_df, file = de_path, row.names = FALSE, quote = TRUE)
write.csv(cluster_resolution_df, file = cluster_resolution_path, row.names = FALSE, quote = TRUE)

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
    cluster_annotations_csv = annotations_path,
    cell_assignments_csv = assignments_path,
    condition_de_csv = de_path,
    cluster_resolutions_csv = cluster_resolution_path,
    figures_dir = figures_dir
  ),
  cluster_annotations = annotation_df,
  de_cell_types = sort(unique(as.character(de_df$cell_type))),
  mean_ifn_score = mean(combined$ifn_score),
  parameters = list(
    species = opt$species,
    min_genes = opt$`min-genes`,
    min_cells = opt$`min-cells`,
    max_mt_pct = opt$`max-mt-pct`,
    n_top_genes = opt$`n-top-genes`,
    dims = opt$dims,
    resolution = opt$resolution,
    cluster_resolutions = cluster_resolutions
  )
)

write.csv(
  data.frame(
    metric = c("framework", "n_samples", "n_cells", "n_genes", "n_clusters", "mean_ifn_score"),
    value = c("seurat", nrow(manifest), ncol(combined), nrow(combined), length(cluster_list), mean(combined$ifn_score))
  ),
  file = opt$metrics,
  row.names = FALSE,
  quote = TRUE
)

write_json(summary, path = opt$summary, auto_unbox = TRUE, pretty = TRUE)
