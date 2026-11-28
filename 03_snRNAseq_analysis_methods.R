# Configure BRYOPSIS_PROJECT_ROOT as the project directory.
# Put input files under data/ and generated files under results/.
project_root <- normalizePath(
  Sys.getenv("BRYOPSIS_PROJECT_ROOT", unset = "."),
  mustWork = FALSE
)
data_dir <- file.path(project_root, "data")
results_dir <- file.path(project_root, "results")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

go_annotation_file <- file.path(data_dir, "annotations", "C4_GO.csv")
cluster_bulk_file <- file.path(data_dir, "bulk", "Cluster_bulk.csv")
bulk_counts_file <- file.path(data_dir, "bulk", "231106_rawcount.txt")
cluster_gene_list_file <- file.path(data_dir, "bulk", "Cluster2_list.txt")

# GO enrichment using topGO
gene2go_raw <- read.csv(go_annotation_file)
geneID2GO <- strsplit(gene2go_raw$GO, split = ",")
names(geneID2GO) <- gene2go_raw$GeneID

# ---- 3. Cluster-wise topGO analysis ----
cluster_ids <- unique(markers_filt$cluster)
results_list <- list()
for (cl in cluster_ids) {
  # Extract genes assigned to the current cluster
  genes_in_cluster <- markers_filt %>%
    filter(cluster == cl) %>%
    pull(gene) %>%
    unique()
  # Define the gene universe
  all_genes <- unique(markers_filt$gene)
  # binary vector: 1 = enriched gene, 0 = background
  geneList <- factor(as.integer(all_genes %in% genes_in_cluster))
  names(geneList) <- all_genes
  # Create the topGO data object
  GOdata <- new("topGOdata",
                description = paste("Cluster", cl),
                ontology = "BP", # Choose from "BP", "MF", or "CC".
                allGenes = geneList,
                annot = annFUN.gene2GO,
                gene2GO = geneID2GO)
  # Fisher’s exact test
  resultFisher <- runTest(GOdata, algorithm = "weight01", statistic = "fisher")
  # Store the enrichment results in a table
  allRes <- GenTable(GOdata, Fisher = resultFisher, topNodes = 20)
  results_list[[paste0("Cluster_", cl)]] <- allRes
}

go_df <- bind_rows(
  lapply(names(results_list), function(cl) {
    df <- results_list[[cl]]
    df$Cluster <- cl
    df
  })
)
# Convert the Fisher p-value column to numeric
go_df <- go_df %>%
  mutate(
    Fisher = as.numeric(Fisher),
    negLogP = -log10(Fisher),
    Significant = as.numeric(Significant)
  )
# Keep the 20 lowest-p-value GO terms per cluster to keep the plot readable
go_top <- go_df %>%
  group_by(Cluster) %>%
  slice_min(order_by = Fisher, n = 20) %>%
  ungroup()
write.csv(go_top, file = file.path(results_dir, "snRNAseq_BP_GO.csv"), row.names = FALSE)

# Create the bubble plot
ggplot(go_top, aes(
  x = Cluster,
  y = fct_reorder(Term, negLogP),
  size = Significant,
  color = negLogP
)) +
  geom_point(alpha = 0.8) +
  scale_color_gradient(low = "skyblue", high = "red") +
  scale_size(range = c(3, 10)) +
  theme_minimal(base_size = 14) +
  labs(
    x = "Cluster",
    y = "GO Term (Biological Process)",
    color = "-log10(p)",
    size = "Significant genes"
  ) +
  theme(
    axis.text.y = element_text(size = 10),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )
# ---- Compare GO enrichment between clusters and bulk RNA-seq ----
df <- read.csv(cluster_bulk_file)
df$Term <- factor(df$Term, levels = rev(unique(df$Term)))
df$Cluster <- factor(df$Cluster, levels = unique(df$Cluster))

a <- ggplot(df, aes(x = Cluster, y = Term)) +
  geom_point(aes(size = Annotated, color = negLogP)) +
  scale_color_gradient(low = "lightblue", high = "red") +
  scale_size(range = c(3, 10)) +
  theme_bw(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.major = element_line(color = "grey90")
  ) +
  labs(
    x = "Cluster",
    y = "GO Term",
    color = "-log10(p)",
    size = "Annotated Genes",
    title = "GO Enrichment Bubble Plot"
  )
ggsave(file.path(results_dir, "Cluster_bulk.svg"),
       plot = a,
       width = 12,
       height = 9,
       units = "in")

# GSEA using bulk RNA-seq data
library(DESeq2)
library(tidyverse)
counts <- read.delim(bulk_counts_file, row.names = 1, check.names = FALSE)
coldata <- tibble(
  sample = colnames(counts)
) %>%
  mutate(
    region  = str_extract(sample, "Feather|Main_axis|Rhizoid"),
    batch = str_extract(sample, "1|2|3|4")
  ) %>%
  column_to_rownames("sample")

coldata
# Create the DESeq2 object
library(DESeq2)
dds <- DESeqDataSetFromMatrix(countData = round(as.matrix(counts)),
                              colData   = coldata,
                              design    = ~ batch + region)
dds <- dds[rowSums(counts(dds)) >= 10, ]
dds <- DESeq(dds)
resultsNames(dds)
res_Feather <- results(dds, contrast = c("region", "Feather", "Main_axis"))
res_Feather2 <- results(dds, contrast = c("region", "Feather", "Rhizoid"))
# Main-axis contrasts
res_Main <- results(dds, contrast = c("region", "Main_axis", "Feather"))
res_Main2 <- results(dds, contrast = c("region", "Main_axis", "Rhizoid"))
# Rhizoid contrasts
res_Rhizoid <- results(dds, contrast = c("region", "Rhizoid", "Feather"))
res_Rhizoid2 <- results(dds, contrast = c("region", "Rhizoid", "Main_axis"))
# Side-branch contrasts
rank_Feather <- rowMeans(
  cbind(res_Feather$log2FoldChange,
        res_Feather2$log2FoldChange),
  na.rm = TRUE
)
names(rank_Feather) <- rownames(res_Feather)
rank_Feather <- sort(rank_Feather, decreasing = TRUE)
# Main-axis contrasts
rank_Main <- rowMeans(
  cbind(res_Main$log2FoldChange,
        res_Main2$log2FoldChange),
  na.rm = TRUE
)
names(rank_Main) <- rownames(res_Main)
rank_Main <- sort(rank_Main, decreasing = TRUE)
# Rhizoid contrasts
rank_Rhizoid <- rowMeans(
  cbind(res_Rhizoid$log2FoldChange,
        res_Rhizoid2$log2FoldChange),
  na.rm = TRUE
)
names(rank_Rhizoid) <- rownames(res_Rhizoid)
rank_Rhizoid <- sort(rank_Rhizoid, decreasing = TRUE)

rank_Feather  <- rank_Feather[!is.na(rank_Feather)]
rank_Main     <- rank_Main[!is.na(rank_Main)]
rank_Rhizoid  <- rank_Rhizoid[!is.na(rank_Rhizoid)]

summary(rank_Feather)
summary(rank_Main)
summary(rank_Rhizoid)
hist(rank_Rhizoid, breaks = 100)

#if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
#BiocManager::install("fgsea")
library(fgsea)
cluster0_genes <- scan(cluster_gene_list_file, what = character())
fgsea_Feather <- fgsea(
  pathways = list(cluster0 = cluster0_genes),
  stats    = rank_Feather,
  nperm    = 100000
)
fgsea_Main <- fgsea(
  pathways = list(cluster0 = cluster0_genes),
  stats    = rank_Main,
  nperm    = 100000
)
fgsea_Rhizoid <- fgsea(
  pathways = list(cluster0 = cluster0_genes),
  stats    = rank_Rhizoid,
  nperm    = 100000
)
fgsea_Feather
fgsea_Main
fgsea_Rhizoid

# Monocle 3 trajectory and pseudotime analysis
# Requires a processed Seurat object named `seu` in the current R session.
# The workflow follows the study Methods: k = 20, resolution = 0.3,
# and a learned graph with partitions and loops disabled.
suppressPackageStartupMessages({
  library(monocle3)
  library(SeuratWrappers)
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(ggplot2)
})

if (!exists("seu")) {
  stop(
    "A processed Seurat object named 'seu' is required. Run the Seurat workflow first."
  )
}

# Copy the Seurat UMAP embedding and cluster identities into a Monocle cell_data_set.
seu$seurat_cluster <- as.character(Seurat::Idents(seu))
cds <- SeuratWrappers::as.cell_data_set(seu)
reducedDims(cds)$UMAP <- Seurat::Embeddings(
  seu,
  reduction = "umap"
)
colData(cds)$seurat_cluster <- as.character(
  Seurat::Idents(seu)
)

# Re-cluster cells in the Seurat UMAP space and learn the trajectory graph.
cds <- monocle3::cluster_cells(
  cds,
  reduction_method = "UMAP",
  k = 20,
  cluster_method = "leiden",
  resolution = 0.3
)
cds <- monocle3::learn_graph(
  cds,
  use_partition = FALSE,
  close_loop = FALSE,
  learn_graph_control = list(minimal_branch_len = 20)
)

# Save a labeled graph so the principal graph node corresponding to "Node 1"
# can be identified. The displayed Monocle node ID is used below as the root.
monocle3_output_dir <- file.path(results_dir, "Monocle3")
dir.create(monocle3_output_dir, recursive = TRUE, showWarnings = FALSE)
trajectory_plot <- monocle3::plot_cells(
  cds,
  reduction_method = "UMAP",
  color_cells_by = "seurat_cluster",
  label_groups_by_cluster = FALSE,
  label_leaves = TRUE,
  label_branch_points = TRUE,
  label_principal_points = TRUE
)
ggplot2::ggsave(
  filename = file.path(monocle3_output_dir, "monocle3_trajectory_nodes.pdf"),
  plot = trajectory_plot,
  width = 6,
  height = 5
)

# For non-interactive runs, set MONOCLE3_ROOT_NODE to the Monocle graph ID
# corresponding to "Node 1" (for example, a value such as "Y_21").
# In an interactive R session, order_cells() opens a plot for root-node selection.
root_pr_node <- Sys.getenv("MONOCLE3_ROOT_NODE", unset = "")
if (nzchar(root_pr_node)) {
  available_root_nodes <- igraph::V(
    monocle3::principal_graph(cds)[["UMAP"]]
  )$name
  if (!root_pr_node %in% available_root_nodes) {
    stop(
      "MONOCLE3_ROOT_NODE is not present in the learned graph. Check ",
      file.path(monocle3_output_dir, "monocle3_trajectory_nodes.pdf"),
      " and set MONOCLE3_ROOT_NODE to the ID for Node 1."
    )
  }
  cds <- monocle3::order_cells(
    cds,
    reduction_method = "UMAP",
    root_pr_nodes = root_pr_node
  )
} else if (interactive()) {
  message("Select the principal graph node corresponding to Node 1 as the root.")
  cds <- monocle3::order_cells(cds, reduction_method = "UMAP")
} else {
  stop(
    "Set MONOCLE3_ROOT_NODE to the Monocle graph ID corresponding to Node 1, ",
    "then rerun this script."
  )
}

# Plot and export the inferred pseudotime values.
pseudotime_plot <- monocle3::plot_cells(
  cds,
  reduction_method = "UMAP",
  color_cells_by = "pseudotime",
  label_leaves = TRUE,
  label_branch_points = TRUE
) +
  ggplot2::scale_color_gradient(low = "#98fb98", high = "#006400")
ggplot2::ggsave(
  filename = file.path(monocle3_output_dir, "monocle3_pseudotime.pdf"),
  plot = pseudotime_plot,
  width = 6,
  height = 5
)
pseudotime_table <- data.frame(
  cell_id = colnames(cds),
  seurat_cluster = as.character(
    colData(cds)$seurat_cluster
  ),
  pseudotime = as.numeric(monocle3::pseudotime(cds)),
  stringsAsFactors = FALSE
)
write.csv(
  pseudotime_table,
  file = file.path(monocle3_output_dir, "monocle3_pseudotime_values.csv"),
  row.names = FALSE
)
saveRDS(
  cds,
  file = file.path(monocle3_output_dir, "monocle3_cell_data_set.rds")
)

