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



# GSEA using domain-enriched genes from the spatial bulk RNA-seq data as gene sets against cluster-ranked gene lists
ibrary(Seurat)
library(fgsea)
library(ggplot2)
library(dplyr)

counts <- read.delim("Bulk_rawcount_path", row.names = 1, check.names = FALSE)
coldata <- tibble(sample = colnames(counts)) %>% mutate(region  = str_extract(sample, "Feather|Main_axis|Rhizoid"),batch = str_extract(sample, "1|2|3|4")) %>%column_to_rownames("sample")

library(DESeq2)
dds <- DESeqDataSetFromMatrix(countData = round(as.matrix(counts)),colData   = coldata,design    = ~ batch + region)
# 多群検定（LRT）
dds <- DESeq(dds, test = "LRT", reduced = ~ batch)
res_LRT <- results(dds)
sig_genes <- rownames(res_LRT)[!is.na(res_LRT$padj) & res_LRT$padj < 0.05]
vsd <- vst(dds, blind = FALSE)
sig_genes <- intersect(sig_genes, rownames(assay(vsd)))
mat <- assay(vsd)[sig_genes, ]
# regionごとの平均発現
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

# デスクトップの対応表（列名: BSMKO, GAC, GMH）
map <- read.csv("~/Desktop/BSMKO_GAC_GMH_mapping.csv", check.names = FALSE,
                na.strings = c("", "NA"), fileEncoding = "UTF-8-BOM")
stopifnot(all(c("BSMKO", "GAC", "GMH") %in% names(map)))
norm_id <- function(x) sub("\\.\\d+$", "", trimws(as.character(x)))
pairs <- data.frame(alias = norm_id(unlist(map[c("BSMKO", "GAC", "GMH")], use.names = FALSE)),
                    bsmko = norm_id(rep(map$BSMKO, 3)))
pairs <- pairs[!is.na(pairs$alias) & nzchar(pairs$alias) & !is.na(pairs$bsmko) & nzchar(pairs$bsmko), ]
by_id <- split(pairs$bsmko, pairs$alias)
if (any(vapply(by_id, function(x) length(unique(x)) > 1, logical(1)))) stop("対応表に複数のBSMKO IDへ対応するIDがあります")
idmap <- vapply(by_id, function(x) unique(x)[1], character(1))

map_path <- function(ids) {
  x <- norm_id(ids); y <- unname(idmap[x])
  direct <- is.na(y) & x %in% rownames(seu); y[direct] <- x[direct]
  unique(y[!is.na(y) & y %in% rownames(seu)])
}
pathways_all <- lapply(bulk_pathways, map_path)
pathway_n <- lengths(pathways_all)  # 絞り込み前に保存
pathways <- pathways_all[pathway_n > 0]
if (!length(pathways)) stop("bulk遺伝子がseuの遺伝子IDに対応していません")


# bulkの遺伝子IDをSeuratのBSMKO IDに変換し、seuに存在する遺伝子だけ残す
pathway_n <- lengths(pathways_all)
pathways <- pathways_all[pathway_n > 0]
clusters <- paste0("Cluster", 0:7)

# rank_listが残っていない場合だけ、FindMarkersから再作成
if (!exists("rank_list") || !length(rank_list)) {
  rank_list <- setNames(lapply(as.character(0:7), function(cl) {
    deg <- FindMarkers(seu, ident.1 = cl, logfc.threshold = 0,
                       min.pct = 0, verbose = FALSE)
    fc_col <- intersect(c("avg_log2FC", "avg_logFC"), names(deg))[1]
    if (is.na(fc_col)) stop("FindMarkers結果にlog2FC列がありません")
    ranks <- setNames(deg[[fc_col]], rownames(deg))
    sort(ranks[is.finite(ranks)], decreasing = TRUE)
  }), clusters)
}

# 全8クラスター×3経路をposとnegで個別に検定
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

# fgsea内部の経路ごとのpadjを保存し、48検定まとめたBH補正を追加
gsea_df$padj_within_call <- gsea_df$padj
gsea_df$padj_BH48 <- p.adjust(gsea_df$pval, method = "BH", n = 48)

# 48通りすべてを並べ、未計算の組み合わせやNAの理由を記録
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
                             ifelse(all_gsea$mapped_gene_n == 0, "対応遺伝子なし、またはseuに該当遺伝子なし",
                                    ifelse(all_gsea$rank_overlap_n == 0, "順位付け遺伝子との重複なし",
                                           "fgsea結果行なし")),
                             ifelse(!is.finite(all_gsea$pval) | !is.finite(all_gsea$NES),
                                    "結果行あり。P値またはNESを推定できず", ""))

# 結果を表示
show_cols <- c("Cluster", "pathway", "bulk_region", "scoreType",
               "mapped_gene_n", "rank_overlap_n", "NES", "pval",
               "padj_BH48", "NA_reason")
print(as.data.frame(all_gsea[, show_cols]), row.names = FALSE)

# leadingEdgeのリスト列を文字列化してCSV保存
all_gsea_csv <- as.data.frame(all_gsea)
list_cols <- vapply(all_gsea_csv, is.list, logical(1))
all_gsea_csv[list_cols] <- lapply(all_gsea_csv[list_cols], function(x)
  vapply(x, function(y) paste(y, collapse = ";"), character(1)))
write.csv(all_gsea_csv, "~/Desktop/GSEA_all_clusters_all_bulk_pos_neg.csv",
          row.names = FALSE, na = "")

library(tidyverse)
df <- read.csv("file_to_path", header = TRUE)
df_sig <- df %>%
  filter(!is.na(padj_BH48), padj_BH48 < 0.05) %>%
  mutate(logP = -log10(pmax(padj_BH48, 1e-50)),
         Cluster = factor(Cluster, levels = paste0("Cluster", 0:7)),
         pathway = factor(pathway, levels = c("SB", "MA", "Rhi")),
         bulk_region = factor(bulk_region, levels = c("Gamete", "Gametophyte")))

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
ggsave("~/Desktop/demo2.svg", plot = k, width = 12, height = 9, units = "in")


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

