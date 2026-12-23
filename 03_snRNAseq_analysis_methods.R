# GO enrichment, reciprocal GSEA and Monocle 3 trajectory analysis
# Run from the same project root as 01 and 02, or set BRYOPSIS_PROJECT_ROOT.
# Run 02 first. Use a fresh R session to avoid reusing a stale rank_list.
# Bulk sample names must encode Feather, Main_axis or Rhizoid and batch 1-4.
# The forward GSEA section is the original Cluster 0 example. Supply a
# whitespace-delimited list of IDs matching the bulk count matrix row names.
# The trajectory section requires manual root selection or MONOCLE3_ROOT_NODE.
project_root <- normalizePath(Sys.getenv("BRYOPSIS_PROJECT_ROOT", unset = "."), mustWork = TRUE)
results_dir <- file.path(project_root, "results", "snRNAseq")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
bulk_counts_file <- file.path(project_root, "data", "bulk", "counts.tsv")
cluster_gene_list_file <- file.path(project_root, "data", "snRNAseq", "cluster0_genes.txt")
go_file <- file.path(project_root, "data", "annotations", "C4_GO.csv")
mapping_file <- file.path(project_root, "data", "annotations", "BSMKO_GAC_GMH_mapping.csv")
gsea_file <- file.path(results_dir, "GSEA_all_clusters_all_bulk_pos_neg.csv")

library(Seurat)
library(dplyr)
if (!exists("seu")) {
  seu <- readRDS(file.path(results_dir, "seurat_clustered.rds"))
}

# GO analysis
library(topGO)
library(tidyr)
library(purrr)

# GO annotation
gene2go_raw <- read.csv(go_file, stringsAsFactors = FALSE)
geneID2GO <- strsplit(gene2go_raw$GO, split = ",[[:space:]]*")
names(geneID2GO) <- gene2go_raw$GeneID
# Map BSMKO IDs to GAC IDs.
# map_df must include the BSMKO and GAC columns.
# BSMKO-GAC-GMH mapping
map_df <- read.csv(mapping_file, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
# Use all features in the Seurat object as the initial background (BSMKO IDs).
background_BSMKO <- rownames(seu)
# BSMKO -> GAC
background_GAC <- map_df$GAC[match(background_BSMKO, map_df$BSMKO)]
# Remove missing and duplicate IDs.
background_GAC <- unique(background_GAC[!is.na(background_GAC)])
# Retain genes with GO annotations.
all_genes <- intersect(background_GAC, names(geneID2GO))
if (!length(all_genes)) {
  stop("No matching GO background genes. Check BSMKO/GAC IDs and version suffixes in both CSV files.")
}
length(all_genes)


# Convert marker IDs to GAC IDs. The GO analysis uses min.pct = 0.25 for all clusters.
markers <- FindAllMarkers(seu, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.5, test.use = "wilcox")
markers_filt <- markers %>% dplyr::filter(p_val_adj < 0.01)
markers2 <- merge(markers_filt,map_df,by.x = "gene",by.y = "BSMKO",all.x = TRUE)
markers2$gene <- markers2$GAC
# Retain only markers in the background gene set.
markers2 <- markers2 %>% dplyr::filter(!is.na(gene), gene %in% all_genes)
# List the clusters.
clusters <- sort(unique(markers2$cluster))
# Store results for each ontology.
ontologies <- c("CC", "BP", "MF")
GO_results <- list()

for (cl in sort(unique(markers2$cluster))) {
  genes_in_cluster <- unique(markers2$gene[markers2$cluster == cl])
  geneList <- factor(as.integer(all_genes %in% genes_in_cluster))
  names(geneList) <- all_genes
  
  for (ont in ontologies) {
    GOdata <- new("topGOdata", description = paste("Cluster", cl, ont), ontology = ont, allGenes = geneList, annot = annFUN.gene2GO, gene2GO = geneID2GO)
    resultFisher <- runTest(GOdata, algorithm = "weight01", statistic = "fisher")
    allRes <- GenTable(GOdata, Fisher = resultFisher, topNodes = length(usedGO(GOdata)))
    # Use numeric scores so formatted values such as "< 1e-30" are not lost.
    allRes$Fisher <- unname(topGO::score(resultFisher)[allRes$GO.ID])
    allRes <- allRes %>% dplyr::filter(Fisher < 0.05) %>% dplyr::mutate(Cluster = cl, Category = ont) %>% dplyr::select(Cluster, Category, GO.ID, Term, Annotated, Significant, Expected, Fisher)
    GO_results[[paste(cl, ont, sep = "_")]] <- allRes
  }
}

GO_results_df <- bind_rows(GO_results)
write.csv(GO_results_df, file.path(results_dir, "GO_enrichment_all_clusters.csv"), row.names = FALSE)


# GSEA using cluster-enriched marker genes as gene sets against gene lists ranked by differential expression statistics from the spatial bulk RNA-seq data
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
pdf(file.path(results_dir, "rank_Rhizoid_histogram.pdf"))
hist(rank_Rhizoid, breaks = 100)
dev.off()

#if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
#BiocManager::install("fgsea")
library(fgsea)
cluster0_genes <- scan(cluster_gene_list_file, what = character())
if (!any(cluster0_genes %in% names(rank_Feather)))
  stop("No Cluster 0 IDs match the bulk ranking. Check the gene ID format.")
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



# Fig. 2E: GSEA of Cluster 7 markers in gametes and vegetative thalli
# Required inputs: raw gene counts with columns Mga_1 to Mga_3 and Mth_1
# to Mth_3, and a whitespace-delimited list of Cluster 7 GAC identifiers.
library(DESeq2)
library(tidyverse)
library(fgsea)
gamete_counts_file <- file.path(project_root, "data", "gamete", "C4_rawdata.txt")
cluster7_gene_list_file <- file.path(project_root, "data", "snRNAseq", "Cluster7_GAC.txt")
gamete_counts <- read.delim(gamete_counts_file, row.names = 1, check.names = FALSE)
gamete_coldata <- tibble(sample = colnames(gamete_counts)) %>%
  mutate(
    region = str_extract(sample, "Mga|Mth"),
    batch = str_extract(sample, "1|2|3")
  ) %>%
  column_to_rownames("sample")
if (anyNA(gamete_coldata) || ncol(gamete_counts) != 6L ||
    !all(dim(table(gamete_coldata)) == c(2L, 3L)) ||
    any(table(gamete_coldata) != 1L)) {
  stop("Expected one Mga and one Mth sample for each of batches 1, 2 and 3.")
}

# Fit the batch-adjusted DESeq2 model.
gamete_dds <- DESeqDataSetFromMatrix(
  countData = round(as.matrix(gamete_counts)),
  colData = gamete_coldata,
  design = ~ batch + region
)
gamete_dds <- DESeq(gamete_dds)
resultsNames(gamete_dds)

# The two contrasts reverse the sign of the same Wald statistic.
res_Mga_vs_Mth <- results(gamete_dds, contrast = c("region", "Mga", "Mth"))
res_Mth_vs_Mga <- results(gamete_dds, contrast = c("region", "Mth", "Mga"))

# Rank genes by the Wald statistic for gametes versus vegetative thalli.
rank_Mga <- rowMeans(cbind(res_Mga_vs_Mth$stat), na.rm = TRUE)
names(rank_Mga) <- rownames(res_Mga_vs_Mth)
rank_Mga <- sort(rank_Mga, decreasing = TRUE)
rank_Mga <- rank_Mga[!is.na(rank_Mga)]

# Rank genes by the Wald statistic for vegetative thalli versus gametes.
rank_Mth <- rowMeans(cbind(res_Mth_vs_Mga$stat), na.rm = TRUE)
names(rank_Mth) <- rownames(res_Mth_vs_Mga)
rank_Mth <- sort(rank_Mth, decreasing = TRUE)
rank_Mth <- rank_Mth[!is.na(rank_Mth)]

summary(rank_Mga)
summary(rank_Mth)
pdf(file.path(results_dir, "rank_Mth_histogram.pdf"))
hist(rank_Mth, breaks = 100)
dev.off()

# Test the same Cluster 7 marker gene set against both rankings.
cluster7_genes <- scan(cluster7_gene_list_file, what = character())
if (!any(cluster7_genes %in% names(rank_Mga)))
  stop("No Cluster 7 IDs match the gamete ranking. Check the gene ID format.")
set.seed(78)
fgsea_Mga <- fgsea(pathways = list(cluster7 = cluster7_genes), stats = rank_Mga)
fgsea_Mth <- fgsea(pathways = list(cluster7 = cluster7_genes), stats = rank_Mth)
print(fgsea_Mga)
print(fgsea_Mth)

# GSEA using domain-enriched genes from the spatial bulk RNA-seq data as gene sets against cluster-ranked gene lists
library(Seurat)
library(fgsea)
library(ggplot2)
library(dplyr)

counts <- read.delim(bulk_counts_file, row.names = 1, check.names = FALSE)
coldata <- tibble(sample = colnames(counts)) %>% mutate(region  = str_extract(sample, "Feather|Main_axis|Rhizoid"),batch = str_extract(sample, "1|2|3|4")) %>%column_to_rownames("sample")

library(DESeq2)
dds <- DESeqDataSetFromMatrix(countData = round(as.matrix(counts)),colData   = coldata,design    = ~ batch + region)
# Likelihood ratio test across the three domains.
dds <- DESeq(dds, test = "LRT", reduced = ~ batch)
res_LRT <- results(dds)
sig_genes <- rownames(res_LRT)[!is.na(res_LRT$padj) & res_LRT$padj < 0.05]
vsd <- vst(dds, blind = FALSE)
sig_genes <- intersect(sig_genes, rownames(assay(vsd)))
mat <- assay(vsd)[sig_genes, ]
# Calculate mean variance-stabilized expression for each domain.
regions <- levels(colData(dds)$region)
region_means <- sapply(regions,function(r) rowMeans(mat[, colData(dds)$region == r, drop = FALSE]))
region_means <- region_means[complete.cases(region_means), ]
get_top_bottom <- function(mean_mat, region, n = 12) {v <- mean_mat[, region]
ord <- order(v, decreasing = TRUE)
n_use <- min(n, length(ord))
c(rownames(mean_mat)[ord][1:n_use],rownames(mean_mat)[ord][(length(ord) - n_use + 1):length(ord)])}

rm <- as.matrix(region_means)
max_region <- colnames(rm)[max.col(rm, ties.method = "first")]
bulk_pathways <- list(SB = rownames(rm)[max_region == "Feather"],
                      MA = rownames(rm)[max_region == "Main_axis"],
                      Rhi = rownames(rm)[max_region == "Rhizoid"])

# Read the identifier mapping (columns: BSMKO, GAC, GMH).
map <- read.csv(mapping_file, check.names = FALSE,
                na.strings = c("", "NA"), fileEncoding = "UTF-8-BOM")
stopifnot(all(c("BSMKO", "GAC", "GMH") %in% names(map)))
norm_id <- function(x) sub("\\.\\d+$", "", trimws(as.character(x)))
pairs <- data.frame(alias = norm_id(unlist(map[c("BSMKO", "GAC", "GMH")], use.names = FALSE)),
                    bsmko = norm_id(rep(map$BSMKO, 3)))
pairs <- pairs[!is.na(pairs$alias) & nzchar(pairs$alias) & !is.na(pairs$bsmko) & nzchar(pairs$bsmko), ]
by_id <- split(pairs$bsmko, pairs$alias)
if (any(vapply(by_id, function(x) length(unique(x)) > 1, logical(1)))) stop("At least one alias maps to multiple BSMKO IDs.")
idmap <- vapply(by_id, function(x) unique(x)[1], character(1))

map_path <- function(ids) {
  x <- norm_id(ids); y <- unname(idmap[x])
  direct <- is.na(y) & x %in% rownames(seu); y[direct] <- x[direct]
  unique(y[!is.na(y) & y %in% rownames(seu)])
}
pathways_all <- lapply(bulk_pathways, map_path)
pathway_n <- lengths(pathways_all)  # Save gene-set sizes before filtering.
pathways <- pathways_all[pathway_n > 0]
if (!length(pathways)) stop("No bulk IDs matched the features in the Seurat object.")


# After conversion to BSMKO IDs, keep nonempty sets of features found in the Seurat object.
pathway_n <- lengths(pathways_all)
pathways <- pathways_all[pathway_n > 0]
clusters <- paste0("Cluster", 0:7)

# Recompute ranks using FindMarkers only if rank_list is unavailable.
if (!exists("rank_list") || !length(rank_list)) {
  rank_list <- setNames(lapply(as.character(0:7), function(cl) {
    deg <- FindMarkers(seu, ident.1 = cl, logfc.threshold = 0,
                       min.pct = 0, verbose = FALSE)
    fc_col <- intersect(c("avg_log2FC", "avg_logFC"), names(deg))[1]
    if (is.na(fc_col)) stop("No log fold-change column was found in the FindMarkers output.")
    ranks <- setNames(deg[[fc_col]], rownames(deg))
    sort(ranks[is.finite(ranks)], decreasing = TRUE)
  }), clusters)
}

# Test positive and negative enrichment separately for eight clusters and three gene sets.
score_types <- c("pos", "neg")
set.seed(78)
gsea_df <- bind_rows(lapply(score_types, function(st) {
  bind_rows(lapply(clusters, function(cl) {
    res <- fgseaMultilevel(pathways = pathways, stats = rank_list[[cl]],
                           scoreType = st, minSize = 1, maxSize = Inf,
                           nPermSimple = 10000, eps = 0)
    res$Cluster <- cl
    res$scoreType <- st
    res
  }))
}))

# Preserve within-call adjusted P values and apply BH correction across all 48 tests.
gsea_df$padj_within_call <- gsea_df$padj
gsea_df$padj_BH48 <- p.adjust(gsea_df$pval, method = "BH", n = 48)

# Record all 48 combinations and explain missing results or estimates.
all_gsea <- expand.grid(Cluster = clusters, pathway = names(bulk_pathways),
                        scoreType = score_types, stringsAsFactors = FALSE)
all_gsea$mapped_gene_n <- unname(pathway_n[all_gsea$pathway])
all_gsea$rank_overlap_n <- mapply(function(cl, pw)
  sum(pathways_all[[pw]] %in% names(rank_list[[cl]])),
  all_gsea$Cluster, all_gsea$pathway)
all_gsea$result_returned <- paste(all_gsea$Cluster, all_gsea$pathway,
                                  all_gsea$scoreType, sep = "|") %in%
  paste(gsea_df$Cluster, gsea_df$pathway, gsea_df$scoreType, sep = "|")
all_gsea <- left_join(all_gsea, gsea_df,
                      by = c("Cluster", "pathway", "scoreType"))
all_gsea$bulk_region <- c(SB = "Feather", MA = "Main_axis", Rhi = "Rhizoid")[all_gsea$pathway]
all_gsea$NA_reason <- ifelse(!all_gsea$result_returned,
                             ifelse(all_gsea$mapped_gene_n == 0, "No mapped genes in the Seurat object",
                                    ifelse(all_gsea$rank_overlap_n == 0, "No overlap with the ranked genes",
                                           "No result returned by fgsea")),
                             ifelse(!is.finite(all_gsea$pval) | !is.finite(all_gsea$NES),
                                    "P value or NES could not be estimated", ""))

# Display results.
show_cols <- c("Cluster", "pathway", "bulk_region", "scoreType",
               "mapped_gene_n", "rank_overlap_n", "NES", "pval",
               "padj_BH48", "NA_reason")
print(as.data.frame(all_gsea[, show_cols]), row.names = FALSE)

# Convert list columns, including leadingEdge, to strings before writing the CSV.
all_gsea_csv <- as.data.frame(all_gsea)
list_cols <- vapply(all_gsea_csv, is.list, logical(1))
all_gsea_csv[list_cols] <- lapply(all_gsea_csv[list_cols], function(x)
  vapply(x, function(y) paste(y, collapse = ";"), character(1)))
write.csv(all_gsea_csv, gsea_file,
          row.names = FALSE, na = "")

library(tidyverse)
df <- read.csv(gsea_file, header = TRUE)
df_sig <- df %>%
  dplyr::filter(!is.na(padj_BH48), padj_BH48 < 0.05) %>%
  mutate(logP = -log10(pmax(padj_BH48, 1e-50)),
         Cluster = factor(Cluster, levels = paste0("Cluster", 0:7)),
         pathway = factor(pathway, levels = c("SB", "MA", "Rhi")),
         bulk_region = factor(bulk_region, levels = c("Feather", "Main_axis", "Rhizoid"),
                              labels = c("Side branch", "Main axis", "Rhizoid")))

if (nrow(df_sig) > 0L) {
  k <- ggplot(df_sig, aes(x = bulk_region, y = Cluster)) +
    geom_point(aes(size = logP, color = NES)) +
    scale_color_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
    scale_size(range = c(2, 8), name = "-log10(FDR)") +
    facet_grid(. ~ pathway) +
    theme_bw() +
    labs(x = "Domain", y = "Cluster", color = "NES") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
          axis.text.y = element_text(color = "black"),
          strip.background = element_rect(fill = "white"),
          panel.grid.major = element_line(color = "#E5E5E5", linewidth = 0.4))
  k
  ggsave(file.path(results_dir, "GSEA_all_clusters_all_bulk_pos_neg.svg"), plot = k, width = 12, height = 9, units = "in")
} else {
  message("No significant gene sets at BH-adjusted P < 0.05. Skipping the dot plot.")
}


# Monocle 3 trajectory and pseudotime analysis
# Uses the Seurat object loaded above.
# Original analysis settings: k = 20, resolution = 0.3,
# with partitions and loops disabled during graph learning.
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
