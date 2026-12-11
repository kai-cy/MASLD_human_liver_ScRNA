library(Seurat)   # 5.1.0
library(ggplot2)  # 4.0.2
library(Matrix)   # 1.7-0
library(hdf5r)    # 1.3.11
library(SingleR)  # 2.6.0

options(Seurat.object.assay.version = "v5")
set.seed(192740)

# 1. Settings
input_dir <- "data/raw/GSE192740_human"
n_pcs <- 30
resolutions <- c(0.2, 0.4, 0.6, 0.8, 1.0)
main_resolution <- 0.4
min_cells_per_profile <- 10

run_id <- paste0("basic_", format(Sys.time(), "%Y%m%d_%H%M%S"), "_", Sys.getpid())
figures <- file.path("results/figures", run_id)
tables <- file.path("results/tables", run_id)
objects <- file.path("results/objects", run_id)
dir.create(figures, recursive = TRUE)
dir.create(tables, recursive = TRUE)
dir.create(objects, recursive = TRUE)
message("Run ID: ", run_id)

save_plot <- function(plot, name, width = 9, height = 6) {
  ggsave(file.path(figures, paste0(name, ".pdf")), plot,
         width = width, height = height, device = grDevices::cairo_pdf)
  ggsave(file.path(figures, paste0(name, ".png")), plot,
         width = width, height = height, dpi = 220, bg = "white")
}

save_table <- function(data, name) {
  write.table(data, file.path(tables, paste0(name, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

# 2. Read the raw RNA counts and the original Atlas annotations.
# H5AD stores raw/X as cells x genes in CSR format.
# The same sparse arrays can be read as genes x cells in R's CSC format.
message("Reading raw counts and matching cell barcodes")
h5ad <- H5File$new(file.path(input_dir, "GSE192740_human_CELLxGENE.h5ad"), mode = "r")
raw <- h5ad[["raw/X"]]
obs <- h5ad[["obs"]]
var <- h5ad[["raw/var"]]
stopifnot(identical(h5attr(raw, "encoding-type"), "csr_matrix"))

barcodes <- as.character(obs[[h5attr(obs, "_index")]][])
ensembl <- as.character(var[[h5attr(var, "_index")]][])
feature_name <- var[["feature_name"]]
if (inherits(feature_name, "H5Group")) {
  gene_symbols <- as.character(feature_name[["categories"]][])
  gene_symbols <- gene_symbols[as.integer(feature_name[["codes"]][]) + 1L]
} else {
  gene_symbols <- as.character(feature_name[])
}
missing_symbol <- is.na(gene_symbols) | !nzchar(gene_symbols)
gene_symbols[missing_symbol] <- ensembl[missing_symbol]
gene_names <- make.unique(gsub("[_|]", "-", gene_symbols), sep = "-duplicate-")

counts <- sparseMatrix(
  i = as.integer(raw[["indices"]][]),
  p = as.integer(raw[["indptr"]][]),
  x = as.numeric(raw[["data"]][]),
  index1 = FALSE,
  dims = rev(as.integer(h5attr(raw, "shape"))),
  dimnames = list(gene_names, barcodes)
)
h5ad$close_all()

atlas <- read.csv(file.path(input_dir, "annot_humanAll.csv"))
stopifnot(!anyDuplicated(atlas$cell), !anyDuplicated(barcodes))
atlas <- atlas[match(barcodes, atlas$cell), ]
stopifnot(identical(atlas$cell, barcodes))
rownames(atlas) <- atlas$cell

liver <- CreateSeuratObject(counts = counts, project = "GSE192740_human")
liver$atlas_cell_type <- atlas$annot
liver$patient <- atlas$patient
liver$sample <- atlas$sample
liver$typeSample <- atlas$typeSample
liver$diet <- atlas$diet
liver$digest <- atlas$digest
rm(counts, atlas)
invisible(gc())

gene_metadata <- data.frame(gene_symbol = gene_symbols, ensembl_id = ensembl, row.names = gene_names)
liver[["RNA"]] <- AddMetaData(liver[["RNA"]], gene_metadata)

# 3. QC summaries. The H5AD already contains the Atlas QC-passing cells.
# Keep scRNA-seq, CITE-seq RNA, and snRNA-seq for the initial liver reference.
mito_genes <- gene_names[grepl("^MT-", gene_symbols)]
stopifnot(length(mito_genes) > 0L)
liver[["percent.mt"]] <- PercentageFeatureSet(liver, features = mito_genes)
qc_columns <- c("nCount_RNA", "nFeature_RNA", "percent.mt")
qc <- liver[[]]
qc_by_sample <- aggregate(qc[, qc_columns],
                          by = qc[, c("patient", "sample", "typeSample")], FUN = median)
save_table(qc_by_sample, "qc_medians_by_sample")
qc_counts <- as.data.frame(table(sample = qc$sample, assay = qc$typeSample))
save_table(qc_counts[qc_counts$Freq > 0, ], "cell_counts_by_sample")

pdf(file.path(figures, "01_qc_distributions.pdf"), width = 11, height = 8)
par(mfrow = c(2, 2), mar = c(6, 4, 3, 1))
boxplot(log10(nCount_RNA + 1) ~ typeSample, data = qc, outline = FALSE,
        xlab = "Assay", ylab = "log10(UMIs + 1)", main = "Library size")
boxplot(log10(nFeature_RNA + 1) ~ typeSample, data = qc, outline = FALSE,
        xlab = "Assay", ylab = "log10(genes + 1)", main = "Detected genes")
boxplot(percent.mt ~ typeSample, data = qc, outline = FALSE,
        xlab = "Assay", ylab = "% mitochondrial counts", main = "Mitochondrial percentage")
dev.off()
rm(qc)

# 4. Normalize, find variable genes, and run PCA.
message("Normalizing and running PCA")
liver <- NormalizeData(liver, normalization.method = "LogNormalize", scale.factor = 10000)
liver <- FindVariableFeatures(liver, selection.method = "vst", nfeatures = 3000)
liver <- ScaleData(liver, features = VariableFeatures(liver))
liver <- RunPCA(liver, npcs = 50, seed.use = 192740, verbose = FALSE)

pca <- data.frame(PC = seq_along(Stdev(liver[["pca"]])), SD = Stdev(liver[["pca"]]))
save_table(pca, "pca_standard_deviations")
elbow <- ggplot(pca, aes(PC, SD)) +
  geom_line() + geom_point() +
  geom_vline(xintercept = n_pcs, linetype = "dashed", colour = "steelblue") +
  labs(title = paste("PCA elbow plot —", n_pcs, "PCs used"), y = "Standard deviation") +
  theme_bw()
save_plot(elbow, "02_pca_elbow")

# 5. Compare Louvain resolutions, then use the selected resolution for annotation.
message("Clustering and computing UMAP and t-SNE")
liver <- FindNeighbors(liver, reduction = "pca", dims = 1:n_pcs, k.param = 20)
liver <- FindClusters(liver, resolution = resolutions, algorithm = 1, random.seed = 192740)
resolution_columns <- paste0("RNA_snn_res.", resolutions)
main_cluster_column <- paste0("RNA_snn_res.", main_resolution)
liver$seurat_clusters <- liver[[main_cluster_column]][, 1]
Idents(liver) <- "seurat_clusters"

liver <- RunUMAP(liver, reduction = "pca", dims = 1:n_pcs,
                 umap.method = "uwot", seed.use = 192740)
liver <- RunTSNE(liver, reduction = "pca", dims = 1:n_pcs,
                 seed.use = 192740, check_duplicates = FALSE, num_threads = 4)

cluster_sizes <- data.frame()
for (i in seq_along(resolutions)) {
  sizes <- table(liver[[resolution_columns[i]]][, 1])
  cluster_sizes <- rbind(cluster_sizes, data.frame(
    resolution = resolutions[i], cluster = names(sizes), n_cells = as.integer(sizes)
  ))
}
save_table(cluster_sizes, "resolution_cluster_sizes")

# Plot a sample of up to 1,000 cells per cluster. All cells are used for analysis.
plot_cells <- unlist(lapply(split(Cells(liver), Idents(liver)), function(cells) {
  if (length(cells) > 1000) sample(cells, 1000) else cells
}), use.names = FALSE)
for (i in seq_along(resolutions)) {
  plot <- DimPlot(liver, reduction = "umap", group.by = resolution_columns[i],
                  cells = plot_cells, label = TRUE, raster = TRUE, combine = FALSE)[[1]] +
    ggtitle(paste("UMAP — resolution", resolutions[i]))
  save_plot(plot, paste0("03_umap_resolution_", sprintf("%.1f", resolutions[i])))
}
for (reduction in c("umap", "tsne")) {
  for (group in c("seurat_clusters", "patient", "typeSample", "atlas_cell_type")) {
    plot <- DimPlot(liver, reduction = reduction, group.by = group, cells = plot_cells,
                    label = group == "seurat_clusters", raster = TRUE, combine = FALSE)[[1]]
    save_plot(plot, paste0("04_", reduction, "_", group), width = 11)
  }
}
cluster_composition <- as.data.frame(table(
  cluster = liver$seurat_clusters, patient = liver$patient, assay = liver$typeSample
))
save_table(cluster_composition[cluster_composition$Freq > 0, ], "cluster_donor_assay_counts")

# 6. Automatic annotation with SingleR.
# Reference: average expression for each donor and original Atlas cell type.
# Query: average expression for each donor and new cluster.
# Exclude each query donor from its reference. Final labels use donor votes.
message("Running SingleR")
rna <- LayerData(liver, assay = "RNA", layer = "data")

average_profiles <- function(labels) {
  group <- interaction(liver$patient, labels, drop = TRUE)
  group_id <- as.integer(group)
  n_cells <- tabulate(group_id)
  first_cell <- match(seq_along(n_cells), group_id)
  weights <- sparseMatrix(i = seq_along(group_id), j = group_id, x = 1 / n_cells[group_id])
  grouped_rna <- rna %*% weights
  keep <- n_cells >= min_cells_per_profile
  profile_names <- levels(group)[keep]
  expression <- as.matrix(grouped_rna[, keep, drop = FALSE])
  colnames(expression) <- profile_names
  list(expression = expression, donor = liver$patient[first_cell][keep],
       label = as.character(labels[first_cell][keep]), n_cells = n_cells[keep])
}

reference <- average_profiles(liver$atlas_cell_type)
query <- average_profiles(liver$seurat_clusters)
donor_predictions <- data.frame()
for (donor in sort(unique(query$donor))) {
  use_reference <- reference$donor != donor
  use_query <- query$donor == donor
  prediction <- SingleR(
    test = query$expression[, use_query, drop = FALSE],
    ref = reference$expression[, use_reference, drop = FALSE],
    labels = reference$label[use_reference],
    de.method = "classic",
    prune = TRUE
  )
  donor_predictions <- rbind(donor_predictions, data.frame(
    patient = donor, cluster = query$label[use_query], n_cells = query$n_cells[use_query],
    predicted_label = prediction$labels, pruned_label = prediction$pruned.labels,
    delta_next = prediction$delta.next
  ))
}
save_table(donor_predictions, "singler_cluster_donor_predictions")

annotation <- data.frame()
for (cluster in levels(Idents(liver))) {
  in_cluster <- as.character(Idents(liver)) == cluster
  votes <- donor_predictions$pruned_label[donor_predictions$cluster == cluster]
  ranked_votes <- sort(table(votes), decreasing = TRUE)
  candidate <- NA_character_
  n_agree <- 0L
  if (length(ranked_votes) > 0L) {
    candidate <- names(ranked_votes)[1]
    n_agree <- as.integer(ranked_votes[1])
  }
  support <- if (length(votes) > 0L) n_agree / length(votes) else NA_real_
  auto_label <- if (n_agree >= 2L && support >= 0.60) candidate else "Unassigned"
  atlas_labels <- sort(table(liver$atlas_cell_type[in_cluster]), decreasing = TRUE)
  annotation <- rbind(annotation, data.frame(
    cluster = cluster, n_cells = sum(in_cluster), n_donors = length(votes),
    donor_vote_share = support, singler_candidate = candidate, auto_annotation = auto_label,
    atlas_majority = names(atlas_labels)[1], atlas_majority_share = max(atlas_labels) / sum(in_cluster),
    manual_annotation = ""
  ))
}
save_table(annotation, "cluster_annotation_for_review")
liver$auto_annotation <- annotation$auto_annotation[
  match(as.character(Idents(liver)), annotation$cluster)
]
liver$manual_annotation <- rep(NA_character_, ncol(liver))
for (reduction in c("umap", "tsne")) {
  plot <- DimPlot(liver, reduction = reduction, group.by = "auto_annotation",
                  cells = plot_cells, raster = TRUE, combine = FALSE)[[1]]
  save_plot(plot, paste0("05_", reduction, "_auto_annotation"), width = 11)
}
rm(rna, reference, query)

# 7. Positive cluster markers on all cells, using the selected resolution.
message("Running FindAllMarkers")
Idents(liver) <- "seurat_clusters"
markers <- FindAllMarkers(
  liver, assay = "RNA", slot = "data", test.use = "wilcox", only.pos = TRUE,
  min.pct = 0.10, logfc.threshold = 0.25, return.thresh = 0.05,
  max.cells.per.ident = Inf, random.seed = 192740
)
if (nrow(markers) == 0L) stop("No markers returned. Check the messages above.")
markers <- markers[order(as.integer(as.character(markers$cluster)),
                         markers$p_val_adj, -markers$avg_log2FC), ]
markers$ensembl_id <- gene_metadata[markers$gene, "ensembl_id"]
save_table(markers, "find_all_markers")
top20 <- do.call(rbind, lapply(split(markers, markers$cluster), head, n = 20))
save_table(top20, "top20_markers_by_cluster")

top3 <- do.call(rbind, lapply(split(markers, markers$cluster), head, n = 3))
marker_plot <- DotPlot(liver, features = unique(top3$gene), group.by = "seurat_clusters") +
  coord_flip() + theme_bw()
save_plot(marker_plot, "06_top_marker_dotplot", width = 11,
          height = max(7, length(unique(top3$gene)) * 0.18))

# 8. Save the annotated object, raw counts, clustering, and embeddings.
liver@misc$analysis_settings <- list(n_pcs = n_pcs, main_resolution = main_resolution,
                                    resolutions = resolutions, input = input_dir)
save_table(data.frame(cell = Cells(liver), liver[[]]), "cell_metadata")
writeLines(capture.output(sessionInfo()), file.path(tables, "session_info.txt"))
rds <- file.path(objects, "GSE192740_human_basic.rds")
saveRDS(liver, paste0(rds, ".partial"))
stopifnot(file.rename(paste0(rds, ".partial"), rds))
message("Completed. Seurat RDS: ", rds)
