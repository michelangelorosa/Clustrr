## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>",
  fig.width = 7,
  fig.height = 5,
  warning = FALSE,
  message = FALSE
)

## ----library-loading----------------------------------------------------------
library(Clustrr)
library(SummarizedExperiment)
library(magrittr)  # For pipe
library(ggplot2)   # For plot customisation

## ----pipeline-execution-------------------------------------------------------
# Set seed for reproducibility of the k-means clustering results
set.seed(4607)

# Execute the pipeline
se_pipeline <- loadExpressionData(geo_accession = "GSE4607") %>%
   # Retrieves septic shock study GSE4607 from Gemma
   
   normaliseData(method = "None", log = FALSE) %>%  
   # Perform data cleaning and sanity checks without additional normalisation 
   
   runClustering(
     method = "kmeans",  # Use k-means
     n_clusters = 2      # Target the identification of 2 distinct clusters
    ) %>%
   
   runClusterEnrichment(gene_sets = fetchGeneSets("human", "H"))
   # Perform Enrichment using MSigDB Hallmark gene sets for biological interpretation

# Display the number of genes assigned to each identified cluster
table(rowData(se_pipeline)$Cluster)

## ----metadata-standardization-------------------------------------------------
# Simplify condition names for visualization
se_pipeline$Condition <- se_pipeline$Condition %>%
  gsub("reference substance role", "Ref", .) %>%
  gsub("steroid", "Steroid", .) %>%
  gsub("_Abnormal inflammatory response", "_Inflam", .)

# Display the top entries of the updated condition table
table(se_pipeline$Condition) %>% head()

## ----pca-visualization--------------------------------------------------------
# Generate a PCA plot to visualize global differences between samples
plotClustrrPCA(se_pipeline, color_by = "Condition") +
  ggtitle("PCA: Septic Shock Transcriptional Landscape") +
  theme_minimal(base_size = 12)

## ----cluster-heatmap----------------------------------------------------------
# Visualize the top variable genes using an heatmap
plotClusterHeatmap(
  se_pipeline,
  # Subset to the 35 most variable genes
  n_genes = 35,
  show_rownames = FALSE
)

## ----enrichment-analysis------------------------------------------------------
# Visualise the biological pathways enriched within the  cluster
plotEnrichment(se_pipeline, n_top = 5) +
  ggtitle("Hallmark Pathway Enrichment in Gene Clusters") +
  theme_bw(base_size = 12)

## ----differential-expression--------------------------------------------------
# Classify samples into two broad categories based on condition labels
se_pipeline$Septic_Status <- ifelse(
  grepl("septic shock", se_pipeline$Condition, ignore.case = TRUE), 
  "Septic", 
  "Non-Septic"
)

# Generate a volcano plot
plotVolcano(
  se_pipeline,
  group_col = "Septic_Status",  # Use the newly created status column for grouping
  group1 = "Septic",            # Compare Septic patients
  group2 = "Non-Septic",        # Against Non-Septic controls
  p_threshold = 0.01,           # Cutoff (p < 0.01)
  fc_threshold = 1.0,           # Set a fold change cutoff of 2 (log2 scale)
  n_label = 10                  # Label the top 10 genes
) +
  ggtitle("Differential Expression: Septic vs Non-Septic (Global)") +
  theme_minimal(base_size = 12)

## ----GSEA---------------------------------------------------------------------
# Metrics are derived directly from the SummarizedExperiment assays.
message("Calculating ranking metrics for GSEA...")

# Identification of group indices via colData
idx_septic     <- se_pipeline$Septic_Status == "Septic"
idx_non_septic <- se_pipeline$Septic_Status == "Non-Septic"

# Extraction of normalized assay data (log-transformed)
mat <- assay(se_pipeline, "norm_counts")

# Computation of log2FC as the difference in group means.
# The resulting vector is stored in rowData to maintain object integrity.
rowData(se_pipeline)$logFC <- rowMeans(mat[, idx_septic], na.rm = TRUE) - 
                              rowMeans(mat[, idx_non_septic], na.rm = TRUE)

# Normalized Enrichment Scores (NES).
se_pipeline <- runGSEA(
  se_pipeline, 
  gene_sets = fetchGeneSets("human", "H"), 
  rank_by   = "logFC", 
  minSize   = 15,    
  maxSize   = 500    
)

# Extraction of results from the metadata slot
gsea_res <- metadata(se_pipeline)$gsea_results
head(gsea_res[order(gsea_res$padj), c("pathway", "NES", "pval", "padj")])

## ----gsea-plot----------------------------------------------------------------
# The pathway with the lowest adjusted p-value is selected for plotting.
top_pathway <- gsea_res$pathway[which.min(gsea_res$padj)]

plotGSEA(
  se_pipeline, 
  pathway_name = top_pathway, 
  gene_sets    = fetchGeneSets("human", "H"), 
  rank_by      = "logFC"
)

## ----session------------------------------------------------------------------
sessionInfo()

