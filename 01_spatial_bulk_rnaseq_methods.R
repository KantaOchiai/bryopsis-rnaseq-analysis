# Spatial bulk RNA-seq analysis for Bryopsis sp. KO-2023
#
# Expected inputs (not included in this repository):
#   data/bulk/counts.tsv              raw integer count matrix; genes in rows
#   data/bulk/sample_metadata.csv     columns: sample, domain, batch
#   data/annotations/gene_to_go.csv   columns: GeneID, GO (comma-separated terms)
#
# Set BRYOPSIS_PROJECT_ROOT to the directory containing the data/ and results/
# folders, or run this script from that project directory.

suppressPackageStartupMessages({
  library(DESeq2)
  library(pheatmap)
  library(topGO)
})

project_root <- normalizePath(
  Sys.getenv("BRYOPSIS_PROJECT_ROOT", unset = "."),
  mustWork = FALSE
)
count_file <- file.path(project_root, "data", "bulk", "counts.tsv")
metadata_file <- file.path(project_root, "data", "bulk", "sample_metadata.csv")
go_file <- file.path(project_root, "data", "annotations", "gene_to_go.csv")
output_dir <- file.path(project_root, "results", "bulk")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

for (input_file in c(count_file, metadata_file, go_file)) {
  if (!file.exists(input_file)) {
    stop("Required input file not found: ", input_file)
  }
}

counts <- read.delim(
  count_file,
  row.names = 1,
  check.names = FALSE,
  stringsAsFactors = FALSE
)
metadata <- read.csv(metadata_file, stringsAsFactors = FALSE)
required_metadata_columns <- c("sample", "domain", "batch")
if (!all(required_metadata_columns %in% colnames(metadata))) {
  stop("sample_metadata.csv must contain: ",
       paste(required_metadata_columns, collapse = ", "))
}
if (anyDuplicated(metadata$sample)) {
  stop("Each sample must appear once in sample_metadata.csv.")
}
if (!all(colnames(counts) %in% metadata$sample)) {
  stop("Every count-matrix column must have a matching metadata sample.")
}
metadata <- metadata[match(colnames(counts), metadata$sample), , drop = FALSE]
if (anyNA(metadata[, required_metadata_columns])) {
  stop("Sample metadata contains missing values for sample/domain/batch.")
}
if (any(counts < 0, na.rm = TRUE)) {
  stop("Count matrix must contain non-negative counts.")
}
metadata$domain <- factor(metadata$domain)
metadata$batch <- factor(metadata$batch)
rownames(metadata) <- metadata$sample

# DESeq2 likelihood-ratio test: full model (~ batch + domain) vs. reduced (~ batch)
dds <- DESeqDataSetFromMatrix(
  countData = round(as.matrix(counts)),
  colData = metadata,
  design = ~ batch + domain
)
dds <- DESeq(dds, test = "LRT", reduced = ~ batch)
res_lrt <- results(dds, alpha = 0.05)
res_table <- as.data.frame(res_lrt)
res_table$gene_id <- rownames(res_table)
res_table <- res_table[order(res_table$padj, na.last = TRUE), ]
write.csv(
  res_table,
  file = file.path(output_dir, "lrt_all_genes.csv"),
  row.names = FALSE
)

significant_genes <- rownames(res_lrt)[
  !is.na(res_lrt$padj) & res_lrt$padj < 0.05
]
vsd <- vst(dds, blind = FALSE)
vst_matrix <- assay(vsd)
domains <- levels(colData(dds)$domain)
domain_means <- sapply(domains, function(domain_name) {
  rowMeans(vst_matrix[, colData(dds)$domain == domain_name, drop = FALSE])
})
colnames(domain_means) <- domains

# Select the most and least highly expressed significant genes in each domain.
if (length(significant_genes) == 0) {
  stop("No genes passed the LRT FDR < 0.05 threshold.")
}
significant_means <- domain_means[significant_genes, , drop = FALSE]
select_top_bottom <- function(values, n = 12) {
  ordered <- order(values, decreasing = TRUE)
  n_use <- min(n, length(ordered))
  unique(c(ordered[seq_len(n_use)],
           ordered[seq.int(max(1, length(ordered) - n_use + 1), length(ordered))]))
}
heatmap_indices <- unique(unlist(lapply(domains, function(domain_name) {
  select_top_bottom(significant_means[, domain_name])
})))
heatmap_genes <- rownames(significant_means)[heatmap_indices]
heatmap_matrix <- vst_matrix[heatmap_genes, , drop = FALSE]
heatmap_scaled <- t(scale(t(heatmap_matrix)))
heatmap_scaled <- heatmap_scaled[complete.cases(heatmap_scaled), , drop = FALSE]
annotation_col <- data.frame(domain = colData(dds)$domain)
rownames(annotation_col) <- colnames(vst_matrix)
pheatmap(
  heatmap_scaled,
  annotation_col = annotation_col,
  show_rownames = TRUE,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  fontsize_row = 6,
  fontsize_col = 10,
  main = "Domain-dependent genes (LRT, FDR < 0.05)",
  filename = file.path(output_dir, "domain_dependent_genes_heatmap.pdf")
)

# Assign each significant gene to the domain with its highest mean VST value.
max_domain <- apply(significant_means, 1, function(x) {
  domains[which.max(x)]
})
write.csv(
  data.frame(gene_id = names(max_domain), domain = unname(max_domain)),
  file = file.path(output_dir, "significant_gene_domain_assignment.csv"),
  row.names = FALSE
)

# GO enrichment using topGO weight01/Fisher, separately for each domain and ontology.
go_annotations <- read.csv(go_file, stringsAsFactors = FALSE)
if (!all(c("GeneID", "GO") %in% colnames(go_annotations))) {
  stop("gene_to_go.csv must contain columns named GeneID and GO.")
}
go_annotations <- subset(
  go_annotations,
  !is.na(GO) & GO != "" & GO != "-" & !is.na(GeneID)
)
gene2go <- lapply(split(go_annotations$GO, go_annotations$GeneID), function(x) {
  unique(unlist(strsplit(x, ",", fixed = TRUE)))
})
gene_universe <- rownames(dds)
gene2go <- gene2go[names(gene2go) %in% gene_universe]

for (domain_name in domains) {
  target_genes <- names(max_domain)[max_domain == domain_name]
  target_genes <- intersect(target_genes, names(gene2go))
  annotated_universe <- intersect(gene_universe, names(gene2go))
  if (length(target_genes) == 0) next

  gene_list <- factor(as.integer(annotated_universe %in% target_genes))
  names(gene_list) <- annotated_universe
  for (ontology_name in c("BP", "MF", "CC")) {
    go_data <- new(
      "topGOdata",
      ontology = ontology_name,
      allGenes = gene_list,
      geneSelectionFun = function(x) x == 1,
      annot = annFUN.gene2GO,
      gene2GO = gene2go
    )
    result_weight01 <- runTest(
      go_data,
      algorithm = "weight01",
      statistic = "fisher"
    )
    go_table <- GenTable(
      go_data,
      weight01Fisher = result_weight01,
      orderBy = "weight01Fisher",
      topNodes = length(score(result_weight01))
    )
    go_table$weight01Fisher <- as.numeric(as.character(go_table$weight01Fisher))
    go_table <- subset(go_table, weight01Fisher < 0.05)
    write.csv(
      go_table,
      file = file.path(
        output_dir,
        paste0("topGO_", make.names(domain_name), "_", ontology_name, ".csv")
      ),
      row.names = FALSE
    )
  }
}
