# ==============================================================================
# 1. Load Libraries
# ==============================================================================

library(TCGAbiolinks)
library(dplyr)
library(SummarizedExperiment)
library(DESeq2)
library(pheatmap)
library(ggplot2)
library(org.Hs.eg.db)
library(clusterProfiler)
library(WGCNA)
library(apeglm)
library(ashr)
library(survival)
library(survminer)

data_dir <- "GDCdata"

# ==============================================================================
# 2. Download TCGA-BRCA Data
# ==============================================================================

query_rna <- GDCquery(
  project = "TCGA-BRCA",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts"
)
GDCdownload(query_rna, method = "api", directory = data_dir)
data_rna <- GDCprepare(query_rna, directory = data_dir)

query_clinical <- GDCquery(
  project = "TCGA-BRCA",
  data.category = "Clinical",
  data.type = "Clinical Supplement",
  data.format = "BCR Biotab"
)
GDCdownload(query_clinical, method = "api", directory = data_dir)
clinical_supplement <- GDCprepare(query_clinical)
tcga_brca_clin <- clinical_supplement$clinical_patient_brca

# ==============================================================================
# 3. Clinical Filtering and Sample Selection
# ==============================================================================

# Identify TNBC patients
tnbc_patient_barcodes <- tcga_brca_clin %>%
  filter(
    er_status_by_ihc == "Negative",
    pr_status_by_ihc == "Negative",
    her2_status_by_ihc == "Negative"
  ) %>%
  pull(bcr_patient_barcode)

# Extract TNBC samples (primary tumor only)
is_tnbc <- substr(colnames(data_rna), 1, 12) %in% tnbc_patient_barcodes
is_primary <- substr(colnames(data_rna), 14, 15) == "01"
expression_tnbc <- data_rna[, is_tnbc & is_primary]

# Retain one primary tumor per patient
tnbc_patient_ids <- substr(colnames(expression_tnbc), 1, 12)
expression_tnbc_clean <- expression_tnbc[, !duplicated(tnbc_patient_ids)]

# Extract normal samples from TCGA-BRCA
is_normal <- substr(colnames(data_rna), 14, 15) == "11"
expression_normal <- data_rna[, is_normal]

# Retain one normal sample per patient
normal_patient_ids <- substr(colnames(expression_normal), 1, 12)
expression_normal_clean <- expression_normal[, !duplicated(normal_patient_ids)]

# Combine TNBC + matched Normal
expression_combined <- cbind(
  expression_tnbc_clean,
  expression_normal_clean
)

group <- c(
  rep("TNBC", ncol(expression_tnbc_clean)),
  rep("Normal", ncol(expression_normal_clean))
)
colData(expression_combined)$group <- factor(group)

# ==============================================================================
# 4. Gene Filtering
# ==============================================================================

min_samples <- ceiling(ncol(expression_combined) * 0.10)
keep_genes <- rowSums(assay(expression_combined) >= 10) >= min_samples
expression_combined_filtered <- expression_combined[keep_genes, ]

# ==============================================================================
# 5. Quality Control
# ==============================================================================

dds_qc <- DESeqDataSet(expression_combined_filtered, design = ~ group)
vst <- varianceStabilizingTransformation(dds_qc, blind = FALSE)

# Plot 1: PCA Plot
png("Figures/01_PCA_TNBC_vs_Normal.png", width = 800, height = 800)
plotPCA(vst, intgroup = "group") + 
  ggplot2::ggtitle("PCA - TNBC vs Normal (Filtered Data)")
dev.off()

# Plot 2: Boxplot
png("Figures/02_Boxplot_Sample_Distributions.png", width = 800, height = 600)
boxplot(
  log10(assay(dds_qc) + 1),
  col = "skyblue",
  main = "Sample Count Distributions (log10, Filtered Data)",
  xlab = "Samples",
  ylab = "log10(Counts + 1)",
  outline = FALSE
)
dev.off()

# Plot 3: Top 20 variable genes heatmap 
gene_info <- rowData(expression_combined_filtered)
top_var_genes <- head(order(rowVars(assay(vst)), decreasing = TRUE), 20)
gene_symbols <- gene_info$gene_name[top_var_genes]
gene_symbols <- ifelse(is.na(gene_symbols) | gene_symbols == "", 
                       rownames(vst)[top_var_genes], 
                       gene_symbols)

heatmap_matrix <- assay(vst)[top_var_genes, ]
rownames(heatmap_matrix) <- gene_symbols

annotation_col <- data.frame(
  Group = colData(vst)$group
)
rownames(annotation_col) <- colnames(heatmap_matrix)

png("Figures/03_Heatmap_Top20Genes.png", width = 1000, height = 800)
pheatmap(
  heatmap_matrix,
  scale = "row",
  annotation_col = annotation_col,
  show_colnames = FALSE,
  show_rownames = TRUE,
  main = "Top 20 Most Variable Genes (Filtered Data)"
)
dev.off()

# Print summary
cat("\n========================================\n",
    "QC SUMMARY:\n",
    "----------------------------------------\n",
    "Total samples:", ncol(expression_combined_filtered), "\n",
    "Total genes:", nrow(expression_combined_filtered), "\n",
    "========================================\n\n")

# ==============================================================================
# 6. Differential Expression Analysis
# ==============================================================================

dds <- DESeqDataSet(expression_combined_filtered, design = ~ group)
dds$group <- relevel(dds$group, ref = "Normal")

# Run DESeq2
dds <- DESeq(dds)

# Apply lfcShrink to stabilize fold changes
results_raw <- results(dds, contrast = c("group", "TNBC", "Normal"))
results_shrunk <- lfcShrink(
  dds,
  contrast = c("group", "TNBC", "Normal"),
  type = "ashr"
)

deg <- as.data.frame(results_shrunk)
deg <- deg[
  !is.na(deg$padj) &
    deg$padj < 0.05 &
    abs(deg$log2FoldChange) > 2,
]

cat("DEGs (padj < 0.05 & |log2FC| > 2):", nrow(deg), "\n")
cat("Upregulated in TNBC:", sum(deg$log2FoldChange > 0), "\n")
cat("Downregulated in TNBC:", sum(deg$log2FoldChange < 0), "\n\n")

# ==============================================================================
# 7. Convert ENSEMBL IDs to Gene Symbols and Save
# ==============================================================================

ensembl_ids_base <- sub("\\..*", "", rownames(deg))
gene_symbols <- mapIds(
  org.Hs.eg.db,
  keys = ensembl_ids_base,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

deg_sorted <- deg[order(deg$padj), ]
deg_df <- as.data.frame(deg_sorted)
deg_df$ensembl_id <- rownames(deg_df)
deg_df$gene_symbol <- gene_symbols[sub("\\..*", "", rownames(deg_sorted))]
deg_df$gene_symbol <- ifelse(is.na(deg_df$gene_symbol), 
                             deg_df$ensembl_id, 
                             deg_df$gene_symbol)

deg_df <- deg_df[, c("gene_symbol", "ensembl_id", "baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj")]

if (!dir.exists("Results")) {
  dir.create("Results")
}

write.csv(
  deg_df,
  file = "Results/TNBC_vs_Normal_DEGs.csv",
  row.names = FALSE,
  quote = FALSE
)

cat("DEGs saved\n\n")

# ==============================================================================
# 8. Volcano Plot
# ==============================================================================

png("Figures/04_Volcano_Plot.png", width = 1000, height = 800)
ggplot(deg_df, aes(x = log2FoldChange, y = -log10(padj))) +
  geom_point(aes(color = abs(log2FoldChange) > 2 & padj < 0.05), size = 2) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_vline(xintercept = c(-2, 2), linetype = "dashed") +
  labs(title = "Volcano Plot: TNBC vs Normal", x = "log2 FC (shrunk)", y = "-log10(padj)") +
  theme_minimal() +
  theme(legend.position = "none")
dev.off()

cat("Volcano plot saved\n\n")

# ==============================================================================
# 9. GO Enrichment Analysis
# ==============================================================================

# DEGs
deg_entrez <- mapIds(
  org.Hs.eg.db,
  keys = sub("\\..*", "", deg_df$ensembl_id),
  column = "ENTREZID",
  keytype = "ENSEMBL",
  multiVals = "first"
)

deg_entrez <- unique(na.omit(deg_entrez))

# Background
background_entrez <- mapIds(
  org.Hs.eg.db,
  keys = sub("\\..*", "", rownames(expression_combined_filtered)),
  column = "ENTREZID",
  keytype = "ENSEMBL",
  multiVals = "first"
)

background_entrez <- unique(na.omit(background_entrez))

go_bp <- enrichGO(
  gene = deg_entrez,
  universe = background_entrez,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)

go_bp_df <- as.data.frame(go_bp)

write.csv(
  go_bp_df,
  "Results/GO_Enrichment_BP.csv",
  row.names = FALSE,
  quote = FALSE
)

# ==============================================================================
# 10. Co-Expression Network Analysis (Normal + TNBC Samples)
# ==============================================================================

deg_indices_combined <- match(
  deg_df$ensembl_id,
  rownames(expression_combined_filtered)
)

deg_indices_combined <- deg_indices_combined[!is.na(deg_indices_combined)]

expr_deg_combined <- assay(expression_combined_filtered)[deg_indices_combined, ]

gene_sd_combined <- apply(expr_deg_combined, 1, sd)
expr_deg_combined <- expr_deg_combined[gene_sd_combined > 0, ]

corr_matrix_combined <- cor(
  t(expr_deg_combined),
  method = "pearson",
  use = "pairwise.complete.obs"
)

corr_matrix_combined[abs(corr_matrix_combined) < 0.70] <- 0
diag(corr_matrix_combined) <- 0


# ==============================================================================
# 11. Co-Expression Network Analysis (TNBC Samples Only)
# ==============================================================================

deg_indices_tnbc <- match(
  deg_df$ensembl_id,
  rownames(expression_tnbc_clean)
)

deg_indices_tnbc <- deg_indices_tnbc[!is.na(deg_indices_tnbc)]

expr_deg_tnbc <- assay(expression_tnbc_clean)[deg_indices_tnbc, ]

gene_sd_tnbc <- apply(expr_deg_tnbc, 1, sd)
expr_deg_tnbc <- expr_deg_tnbc[gene_sd_tnbc > 0, ]

corr_matrix_tnbc <- cor(
  t(expr_deg_tnbc),
  method = "pearson",
  use = "pairwise.complete.obs"
)

corr_matrix_tnbc[abs(corr_matrix_tnbc) < 0.70] <- 0
diag(corr_matrix_tnbc) <- 0

# ==============================================================================
# 12. Hub Gene Identification
# ==============================================================================

extract_hub_genes <- function(corr_matrix,
                              deg_table,
                              output_file,
                              top_n = 50) {
  
  degree <- colSums(corr_matrix != 0)
  degree_sorted <- sort(degree, decreasing = TRUE)
  
  hub_ids <- names(degree_sorted)[1:top_n]
  
  hub_symbols <- mapIds(
    org.Hs.eg.db,
    keys = sub("\\..*", "", hub_ids),
    column = "SYMBOL",
    keytype = "ENSEMBL",
    multiVals = "first"
  )
  
  hub_df <- data.frame(
    rank = seq_len(top_n),
    ensembl_id = hub_ids,
    gene_symbol = ifelse(
      is.na(hub_symbols),
      hub_ids,
      hub_symbols
    ),
    degree = degree_sorted[1:top_n],
    log2FoldChange = deg_table$log2FoldChange[
      match(hub_ids, deg_table$ensembl_id)
    ]
  )
  
  write.csv(
    hub_df,
    file = output_file,
    row.names = FALSE,
    quote = FALSE
  )
  
  return(hub_df)
}


hub_df_combined <- extract_hub_genes(
  corr_matrix = corr_matrix_combined,
  deg_table = deg_df,
  output_file = "Results/Hub_Genes_Combined.csv"
)

hub_df_tnbc <- extract_hub_genes(
  corr_matrix = corr_matrix_tnbc,
  deg_table = deg_df,
  output_file = "Results/Hub_Genes_TNBCOnly.csv"
)

# ==============================================================================
# 13. Survival Analysis
# ==============================================================================

tnbc_indices <- which(colData(expression_combined_filtered)$group == "TNBC")

tnbc_barcodes <- colnames(expression_combined_filtered)[tnbc_indices]

tnbc_patients <- substr(tnbc_barcodes, 1, 12)

clinical_tnbc <- tcga_brca_clin %>%
  filter(bcr_patient_barcode %in% tnbc_patients) %>%
  select(
    bcr_patient_barcode,
    vital_status,
    death_days_to,
    last_contact_days_to
  ) %>%
  mutate(
    survival_days = as.numeric(
      ifelse(
        vital_status == "Dead",
        death_days_to,
        last_contact_days_to
      )
    ),
    survival_months = survival_days / 30.4375,
    event = ifelse(vital_status == "Dead", 1, 0)
  ) %>%
  filter(
    !is.na(survival_months),
    survival_months > 0
  )

top_hubs <- hub_df_tnbc$ensembl_id[1:10]

hub_expression <- assay(vst)[top_hubs, tnbc_indices]

colnames(hub_expression) <- tnbc_patients

cox_results <- data.frame()

for (gene in top_hubs) {
  
  gene_expression <- data.frame(
    bcr_patient_barcode = names(hub_expression[gene, ]),
    expression = as.numeric(hub_expression[gene, ])
  )
  
  survival_data <- inner_join(
    clinical_tnbc,
    gene_expression,
    by = "bcr_patient_barcode"
  )
  
  if (nrow(survival_data) < 10) next
  
  fit <- coxph(
    Surv(survival_months, event) ~ expression,
    data = survival_data
  )
  
  fit_summary <- summary(fit)
  
  gene_symbol <- hub_df_tnbc$gene_symbol[
    hub_df_tnbc$ensembl_id == gene
  ]
  
  cox_results <- rbind(
    cox_results,
    data.frame(
      gene_symbol = gene_symbol,
      ensembl_id = gene,
      hazard_ratio = fit_summary$conf.int[1],
      hr_lower = fit_summary$conf.int[3],
      hr_upper = fit_summary$conf.int[4],
      pvalue = fit_summary$coefficients[5],
      n_samples = nrow(survival_data)
    )
  )
  
}

cox_results <- cox_results[
  order(cox_results$pvalue),
]

write.csv(
  cox_results,
  file = "Results/Cox_Regression_TNBCHubGenes.csv",
  row.names = FALSE,
  quote = FALSE
)
  
  # ==============================================================================
  # 14. Kaplan-Meier Survival Curves (Top 3 Hits)
  # ==============================================================================
  
  top_genes <- cox_results$ensembl_id[1:3]
  km_plots_list <- list()
  
  for (i in 1:3) {
    gene <- top_genes[i]
    gene_symbol <- cox_results$gene_symbol[cox_results$ensembl_id == gene]
    
    gene_expression <- data.frame(
      bcr_patient_barcode = names(hub_expression[gene, ]),
      expression = as.numeric(hub_expression[gene, ])
    )
    
    survival_data <- inner_join(clinical_tnbc, gene_expression, by = "bcr_patient_barcode")
    
    # Stratify patients into High vs Low groups based on the cohort median
    median_expr <- median(survival_data$expression, na.rm = TRUE)
    survival_data$group <- ifelse(survival_data$expression > median_expr, "High", "Low")
    
    # Fit the non-parametric Kaplan-Meier model
    km_fit <- survfit(Surv(survival_months, event) ~ group, data = survival_data)
    
    # Generate ggplot object
    p <- ggsurvplot(
      km_fit,
      data = survival_data,
      pval = TRUE,                       
      pval.method = TRUE,                
      risk.table = TRUE,                 
      legend.labs = c("High", "Low"),
      legend.title = paste(gene_symbol, "Level"),
      palette = c("#2E9FDF", "#E7B800"), 
      title = paste(gene_symbol, "Expression vs. Overall Survival"),
      xlab = "Time (Months)",
      ylab = "Overall Survival Probability",
      ggtheme = theme_minimal()          
    )
    
    km_plots_list[[gene_symbol]] <- p
  }
  
  # Save individual high-resolution figures
  if (!dir.exists("Figures")) dir.create("Figures"){
  
  for (symbol in names(km_plots_list)) {
    filename <- paste0("Figures/05_KM_Curve_", symbol, ".png")
    png(filename, width = 700, height = 750, res = 100)
    print(km_plots_list[[symbol]])
    dev.off()
  }
  
  cat("KM curves saved to Figures/ directory.\n")
  
  }
