# Single-nucleus RNA-seq analysis for Bryopsis sp. KO-2023
#
# Expected input (not included in this repository):
#   data/snRNAseq/cellranger/outs/
# Cell Ranger output must include raw_feature_bc_matrix and
# filtered_feature_bc_matrix. Cell Ranger reference/FASTQ inputs are not tracked.
#
# Set BRYOPSIS_PROJECT_ROOT to the directory containing data/ and results/,
# or run this script from that project directory.

suppressPackageStartupMessages({
  library(SoupX)
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(ggplot2)
})

project_root <- normalizePath(
  Sys.getenv("BRYOPSIS_PROJECT_ROOT", unset = "."),
  mustWork = FALSE
)
cellranger_outs <- file.path(
  project_root, "data", "snRNAseq", "cellranger", "outs"
)
output_dir <- file.path(project_root, "results", "snRNAseq")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(cellranger_outs)) {
  stop("Cell Ranger outs directory not found: ", cellranger_outs)
}

# Estimate and correct ambient RNA contamination with SoupX defaults.
soup_channel <- SoupX::load10X(cellranger_outs)
soup_channel <- SoupX::autoEstCont(soup_channel)
corrected_counts <- SoupX::adjustCounts(soup_channel)

# Exclude nuclei with fewer than 100 detected genes at object creation.
seu <- CreateSeuratObject(
  counts = corrected_counts,
  min.cells = 3,
  min.features = 100
)

# Retain nuclei with 200 < nFeature_RNA < 3,500.
seu <- subset(
  seu,
  subset = nFeature_RNA > 200 & nFeature_RNA < 3500
)

# Normalize, identify variable features, scale, and perform PCA.
seu <- NormalizeData(seu)
seu <- FindVariableFeatures(seu)
seu <- ScaleData(seu)
seu <- RunPCA(seu)

# UMAP and graph-based clustering use the first 20 principal components.
seu <- RunUMAP(seu, dims = 1:20)
seu <- FindNeighbors(seu, dims = 1:20)
seu <- FindClusters(seu, resolution = 0.6)

umap_plot <- DimPlot(seu, reduction = "umap", label = TRUE)
ggsave(
  filename = file.path(output_dir, "umap_clusters.pdf"),
  plot = umap_plot,
  width = 8,
  height = 6
)

# Find positive cluster markers with Wilcoxon rank-sum tests. The initial
# min.pct of 0.1 retains the lower-threshold Cluster 4 markers; the reported
# cluster-specific detection threshold is applied below.
markers_all <- FindAllMarkers(
  seu,
  only.pos = TRUE,
  min.pct = 0.1,
  logfc.threshold = 0.5,
  test.use = "wilcox"
)
cluster_id <- as.character(markers_all$cluster)
required_detection <- ifelse(cluster_id == "4", 0.1, 0.25)
markers <- markers_all %>%
  mutate(required_detection = required_detection) %>%
  filter(
    p_val_adj < 0.01,
    pmax(pct.1, pct.2) > required_detection
  ) %>%
  select(-required_detection)
write.csv(
  markers,
  file = file.path(output_dir, "cluster_markers_fdr001.csv"),
  row.names = FALSE
)

saveRDS(seu, file = file.path(output_dir, "seurat_clustered.rds"))
