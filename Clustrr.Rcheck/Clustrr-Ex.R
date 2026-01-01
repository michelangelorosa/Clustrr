pkgname <- "Clustrr"
source(file.path(R.home("share"), "R", "examples-header.R"))
options(warn = 1)
library('Clustrr')

base::assign(".oldSearch", base::search(), pos = 'CheckExEnv')
base::assign(".old_wd", base::getwd(), pos = 'CheckExEnv')
cleanEx()
nameEx("detectOutlierSamples")
### * detectOutlierSamples

flush(stderr()); flush(stdout())

### Name: detectOutlierSamples
### Title: Detect Outlier Samples (PCA-based)
### Aliases: detectOutlierSamples

### ** Examples

# 1. Setup: Create a mock SummarizedExperiment
library(SummarizedExperiment)

# Generate normal data (1000 genes x 20 samples)
mat <- matrix(rnorm(20000), nrow = 1000, ncol = 20)
colnames(mat) <- paste0("Sample", 1:20)

# 2. Introduce an ARTIFICIAL OUTLIER
# Multiply the first sample by 5 to push it far away in PCA space
mat[, 1] <- mat[, 1] * 5

se <- SummarizedExperiment(assays = list(norm_counts = mat))

# 3. Detect Outliers
# This calculates PCA (if missing) and checks distances
se <- detectOutlierSamples(se, sd_threshold = 2.5)

# 4. Check Results in colData
cd <- colData(se)

# View the outlier status
print(cd[, c("IsOutlier", "PCA_Distance")])

# Which specific sample is the outlier? (Should be Sample1)
rownames(cd)[cd$IsOutlier]




cleanEx()
nameEx("fetchGeneSets")
### * fetchGeneSets

flush(stderr()); flush(stdout())

### Name: fetchGeneSets
### Title: Fetch Gene Sets from MSigDB
### Aliases: fetchGeneSets

### ** Examples

# 1. Basic Usage: Get Hallmark Pathways for Human
h_sets <- fetchGeneSets(species = "human", category = "H")
head(names(h_sets))

# 2. Advanced Usage: Get Gene Ontology (Biological Process) for Mouse
# C5 = Ontology Gene Sets
# GO:BP = Biological Process
go_sets <- fetchGeneSets(species = "mouse",
                         category = "C5",
                         subcategory = "GO:BP")

# 3. Integration with Analysis Pipeline
# se <- runClusterEnrichment(se, gene_sets = h_sets)




cleanEx()
nameEx("loadExpressionData")
### * loadExpressionData

flush(stderr()); flush(stdout())

### Name: loadExpressionData
### Title: Loads Gene Expression Data from Files, Gemma or Existing R
###   Objects
### Aliases: loadExpressionData

### ** Examples

## Not run: 
##D # 1. Load via Gemma API (using a GEO ID)
##D se_gemma <- loadExpressionData(geo_accession = "GSE34404")
## End(Not run)

# 2. Load from local flat files
expr_path <- system.file("extdata", "expr.csv", package = "Clustrr")
annot_path <- system.file("extdata", "meta.csv", package = "Clustrr")

if (file.exists(expr_path) && file.exists(annot_path)) {
  se_files <- loadExpressionData(expression_file = expr_path,
                                 annotation_file = annot_path)
}




cleanEx()
nameEx("plotClusterHeatmap")
### * plotClusterHeatmap

flush(stderr()); flush(stdout())

### Name: plotClusterHeatmap
### Title: Plot Clustered Heatmap
### Aliases: plotClusterHeatmap

### ** Examples

# 1. Setup: Create a mock SummarizedExperiment
library(SummarizedExperiment)

# Generate matrix (100 genes x 8 samples)
mat <- matrix(rnorm(800), nrow = 100, ncol = 8)
rownames(mat) <- paste0("Gene", 1:100)
colnames(mat) <- paste0("Sample", 1:8)

# Create Metadata for samples
col_data <- data.frame(Condition = rep(c("Ctrl", "Treat"), 4),
                       row.names = colnames(mat))

se <- SummarizedExperiment(assays = list(norm_counts = mat),
                           colData = col_data)

# 2. Scenario A: No clustering performed yet
# The function will default to hierarchical clustering of rows
plotClusterHeatmap(se, n_genes = 50, annotation_col = "Condition")

# 3. Scenario B: Clustering has been run
# Manually simulate clustering results in rowData
# Assign Genes 1-50 to "Cluster1" and 51-100 to "Cluster2"
clusters <- c(rep("Cluster1", 50), rep("Cluster2", 50))
rowData(se)$Cluster <- clusters

# Now plot: The heatmap will explicitly group rows by these Cluster IDs
plotClusterHeatmap(se, n_genes = 100, annotation_col = "Condition")




cleanEx()
nameEx("plotClustrrPCA")
### * plotClustrrPCA

flush(stderr()); flush(stdout())

### Name: plotClustrrPCA
### Title: Plot PCA Results
### Aliases: plotClustrrPCA

### ** Examples

# 1. Setup: Create a mock SummarizedExperiment with metadata
library(SummarizedExperiment)
library(ggplot2)

# Generate random count matrix
counts <- matrix(rnorm(5000), nrow = 500, ncol = 10)
colnames(counts) <- paste0("S", 1:10)

# Create sample metadata (e.g., Treatment groups and Batches)
col_data <- data.frame(
  Treatment = rep(c("Control", "Treated"), each = 5),
  Batch = rep(c("A", "B"), 5),
  row.names = colnames(counts)
)

se <- SummarizedExperiment(assays = list(norm_counts = counts),
                           colData = col_data)

# 2. Basic Plot (Auto-runs PCA if missing)
# Since we haven't run runPCA() yet, this will trigger the message:
# "PCA data not found. Running runPCA() with defaults..."
p_basic <- plotClustrrPCA(se)
print(p_basic)

# 3. Plot with Aesthetics
# Color by Treatment and Shape by Batch
p_aes <- plotClustrrPCA(se, color_by = "Treatment", shape_by = "Batch")
print(p_aes)

# 1. Setup: Create a mock SummarizedExperiment
library(SummarizedExperiment)
library(ggplot2)

# Generate random count matrix (1000 genes x 10 samples)
mat <- matrix(rnorm(10000), nrow = 1000, ncol = 10)
colnames(mat) <- paste0("Sample", 1:10)
rownames(mat) <- paste0("Gene", 1:1000)

# Create sample metadata (e.g., Condition and Batch)
col_data <- data.frame(
  Condition = rep(c("Control", "Treatment"), each = 5),
  Batch = rep(c("A", "B"), 5),
  row.names = colnames(mat)
)

se <- SummarizedExperiment(assays = list(norm_counts = mat),
                           colData = col_data)

# 2. Basic PCA Plot (Calculated on-the-go)
# Since we haven't run a dedicated runPCA function, this calculates it internally
plotClustrrPCA(se)

# 3. PCA with Metadata Styling
# Color by 'Condition' and Shape by 'Batch'
p <- plotClustrrPCA(se, color_by = "Condition", shape_by = "Batch")
print(p)




cleanEx()
nameEx("plotDataDistribution")
### * plotDataDistribution

flush(stderr()); flush(stdout())

### Name: plotDataDistribution
### Title: Plot Data Distribution (QC)
### Aliases: plotDataDistribution

### ** Examples

# 1. Setup: Create a mock SummarizedExperiment
library(SummarizedExperiment)
library(ggplot2)

# Generate synthetic log-expression data (500 genes x 6 samples)
# We use rnorm to simulate normalised log-values
mat <- matrix(rnorm(3000, mean = 6, sd = 2), nrow = 500, ncol = 6)
colnames(mat) <- paste0("Sample_", 1:6)

se <- SummarizedExperiment(assays = list(norm_counts = mat))

# 2. Plot Density (Default)
# Useful for checking if all samples follow a similar distribution curve
p_dens <- plotDataDistribution(se, type = "density")
print(p_dens)

# 3. Plot Boxplot
# Useful for detecting outliers or median shifts between samples
p_box <- plotDataDistribution(se, type = "boxplot")
print(p_box)




cleanEx()
nameEx("plotEnrichment")
### * plotEnrichment

flush(stderr()); flush(stdout())

### Name: plotEnrichment
### Title: Plot Enrichment Dot Plot
### Aliases: plotEnrichment

### ** Examples

# 1. Setup: Create a mock SummarizedExperiment
library(SummarizedExperiment)
library(ggplot2)

se <- SummarizedExperiment()

# 2. Mock Enrichment Results
# Typically generated by runClusterEnrichment()
# We create a dummy table for 2 clusters
mock_res <- data.frame(
  Cluster = c(rep("C1", 3), rep("C2", 3)),
  Pathway = c(
    "HALLMARK_GLYCOLYSIS", "HALLMARK_HYPOXIA", "HALLMARK_APOPTOSIS",
    "HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT", "HALLMARK_MITOTIC_SPINDLE"
  ),
  Hits = c(15, 12, 10, 20, 18, 14),
  Adj_P_Value = c(1e-5, 1e-4, 0.01, 1e-8, 1e-6, 0.001),
  stringsAsFactors = FALSE
)

# Store in metadata (where the function expects it)
metadata(se)$enrichment_results <- mock_res

# 3. Generate Plot
# Shows top 3 pathways per cluster
p <- plotEnrichment(se, n_top = 3)
print(p)




cleanEx()
nameEx("plotExploratoryHeatmap")
### * plotExploratoryHeatmap

flush(stderr()); flush(stdout())

### Name: plotExploratoryHeatmap
### Title: Plot Exploratory Heatmap
### Aliases: plotExploratoryHeatmap

### ** Examples

# 1. Setup: Create a mock SummarizedExperiment
library(SummarizedExperiment)

# Generate matrix (100 genes x 10 samples)
mat <- matrix(rnorm(1000), nrow = 100, ncol = 10)
rownames(mat) <- paste0("Gene", 1:100)
colnames(mat) <- paste0("Sample", 1:10)

# Add some structure: Genes 1-20 are higher in first 5 samples
mat[1:20, 1:5] <- mat[1:20, 1:5] + 3

# Create Metadata
col_data <- data.frame(
  Group = rep(c("A", "B"), each = 5),
  row.names = colnames(mat)
)

se <- SummarizedExperiment(assays = list(norm_counts = mat),
                           colData = col_data)

# 2. Basic Heatmap (Top 50 variable genes)
# Note: With 50 genes, row names are shown automatically
ph <- plotExploratoryHeatmap(se, n_genes = 50)

# 3. Heatmap with Annotation Bar
# We colour the columns by the "Group" variable in colData
ph_annot <- plotExploratoryHeatmap(se, n_genes = 50, annotation_col = "Group")




cleanEx()
nameEx("plotGSEA")
### * plotGSEA

flush(stderr()); flush(stdout())

### Name: plotGSEA
### Title: Plot GSEA Running Score
### Aliases: plotGSEA

### ** Examples

# 1. Setup: Create a mock SummarizedExperiment
library(SummarizedExperiment)
library(ggplot2)

# Create 100 genes and a "logFC" ranking metric
genes <- paste0("Gene", 1:100)
rd <- data.frame(logFC = rnorm(100), row.names = genes)

# Inject signal: Make Gene1-10 highly positive
rd$logFC[1:10] <- rd$logFC[1:10] + 3

se <- SummarizedExperiment(rowData = rd)

# 2. Define Gene Sets
# Pathway A contains the upregulated genes
my_gene_sets <- list(
  "Pathway_A" = paste0("Gene", 1:10),
  "Pathway_B" = paste0("Gene", 80:90)
)

# 3. Plot GSEA Running Score
# Note: We explicitly pass the gene sets used for the analysis
p <- plotGSEA(se, pathway_name = "Pathway_A", gene_sets = my_gene_sets, rank_by = "logFC")

print(p)




cleanEx()
nameEx("plotGeneDendrogram")
### * plotGeneDendrogram

flush(stderr()); flush(stdout())

### Name: plotGeneDendrogram
### Title: Plot Gene Dendrogram
### Aliases: plotGeneDendrogram

### ** Examples

# 1. Setup: Create a mock SummarizedExperiment
library(SummarizedExperiment)

# Generate matrix (100 genes x 5 samples)
mat <- matrix(rnorm(500), nrow = 100, ncol = 5)
rownames(mat) <- paste0("Gene", 1:100)
colnames(mat) <- paste0("Sample", 1:5)

# Create strong signal for clustering
# Genes 1-20 are high, Genes 21-40 are low
mat[1:20, ] <- mat[1:20, ] + 3
mat[21:40, ] <- mat[21:40, ] - 3

se <- SummarizedExperiment(assays = list(norm_counts = mat))

# 2. Run Hierarchical Clustering FIRST
# This stores 'method="hierarchical"' and 'k=3' in metadata(se)
# Note: If you skip this, plotGeneDendrogram will fail.
se <- runClustering(se, method = "hierarchical", n_clusters = 3)

# 3. Plot the Dendrogram
# The function reads 'k=3' from metadata and draws red boxes automatically
plotGeneDendrogram(se)




cleanEx()
nameEx("plotVolcano")
### * plotVolcano

flush(stderr()); flush(stdout())

### Name: plotVolcano
### Title: Plot Volcano Plot with Labels
### Aliases: plotVolcano

### ** Examples

# 1. Setup: Create a mock SummarizedExperiment
library(SummarizedExperiment)
library(ggplot2)

# Generate random data (1000 genes x 10 samples)
# We simulate log-expression values (e.g., ~ N(10, 2))
mat <- matrix(rnorm(10000, mean = 10, sd = 2), nrow = 1000, ncol = 10)
rownames(mat) <- paste0("Gene", 1:1000)
colnames(mat) <- paste0("Sample", 1:10)

# 2. Inject Signal (Simulate Differential Expression)
# "Upregulate" the first 10 genes in the first 5 samples (Treatment)
# "Downregulate" the next 10 genes
mat[1:10, 1:5]  <- mat[1:10, 1:5] + 3   # Up in Treatment
mat[11:20, 1:5] <- mat[11:20, 1:5] - 3  # Down in Treatment

# Create Metadata
col_data <- data.frame(
  Condition = rep(c("Treatment", "Control"), each = 5),
  row.names = colnames(mat)
)

se <- SummarizedExperiment(assays = list(norm_counts = mat),
                           colData = col_data)

# 3. Generate Volcano Plot
# Compares "Treatment" vs "Control" using the "Condition" column
p <- plotVolcano(se,
                 group_col = "Condition",
                 group1 = "Treatment",
                 group2 = "Control",
                 p_threshold = 0.01,
                 fc_threshold = 1.5)

# 4. Render Plot
print(p)




cleanEx()
nameEx("readGMT")
### * readGMT

flush(stderr()); flush(stdout())

### Name: readGMT
### Title: Read GMT File (Legacy Support)
### Aliases: readGMT

### ** Examples

# 1. Create a dummy GMT file for demonstration
# Format: Name <tab> Description <tab> Gene1 <tab> Gene2 ...
lines <- c(
  "PATHWAY_A\thttp://desc\tGene1\tGene2\tGene3",
  "PATHWAY_B\thttp://desc\tGene4\tGene5"
)

temp_gmt <- tempfile(fileext = ".gmt")
writeLines(lines, temp_gmt)

# 2. Read the file
gene_sets <- readGMT(temp_gmt)

# 3. Inspect the result
print(names(gene_sets))
# [1] "PATHWAY_A" "PATHWAY_B"

print(gene_sets$PATHWAY_A)
# [1] "Gene1" "Gene2" "Gene3"

# Cleanup
unlink(temp_gmt)




cleanEx()
nameEx("runClusterEnrichment")
### * runClusterEnrichment

flush(stderr()); flush(stdout())

### Name: runClusterEnrichment
### Title: Run Cluster Enrichment Analysis (ORA)
### Aliases: runClusterEnrichment

### ** Examples

# 1. Setup: Create a mock SummarizedExperiment
library(SummarizedExperiment)

# Create 100 genes
genes <- paste0("Gene", 1:100)
mat <- matrix(rnorm(1000), nrow = 100, ncol = 10)
rownames(mat) <- genes
colnames(mat) <- paste0("S", 1:10)

se <- SummarizedExperiment(assays = list(norm_counts = mat))

# 2. Simulate Clustering Results (Assign genes to 2 clusters)
# Gene1-10 are in Cluster "C1", Gene11-20 in "C2", rest are unclustered
clusters <- rep(NA, 100)
clusters[1:10] <- "C1"
clusters[11:20] <- "C2"
rowData(se)$Cluster <- clusters

# 3. Define Pathways (Gene Sets)
# Pathway A contains genes 1-5 (Enriched in C1)
# Pathway B contains genes 15-25 (Enriched in C2)
gene_sets <- list(
  "Pathway_A" = paste0("Gene", 1:5),
  "Pathway_B" = paste0("Gene", 15:25),
  "Pathway_C" = paste0("Gene", 80:90) # Noise
)

# 4. Run Enrichment (Scenario: IDs match perfectly)
se <- runClusterEnrichment(se, gene_sets)

# Check results
print(metadata(se)$enrichment_results)




cleanEx()
nameEx("runClustering")
### * runClustering

flush(stderr()); flush(stdout())

### Name: runClustering
### Title: Run Gene Clustering
### Aliases: runClustering

### ** Examples

# 1. Setup: Create a mock SummarizedExperiment
library(SummarizedExperiment)

# Generate synthetic data (100 genes x 10 samples)
mat <- matrix(rnorm(1000), nrow = 100, ncol = 10)
rownames(mat) <- paste0("Gene", 1:100)
colnames(mat) <- paste0("Sample", 1:10)

# Create Structure so clustering has something to find:
# Group A (Genes 1-30): High in first 5 samples
mat[1:30, 1:5] <- mat[1:30, 1:5] + 3

# Group B (Genes 31-60): High in last 5 samples
mat[31:60, 6:10] <- mat[31:60, 6:10] + 3

# Group C (Genes 61-100): Random noise (no added signal)

se <- SummarizedExperiment(assays = list(norm_counts = mat))

# 2. Run K-Means Clustering (Targeting 3 clusters)
se_km <- runClustering(se, method = "kmeans", n_clusters = 3)

# Inspect results: Check distribution of genes per cluster
table(rowData(se_km)$Cluster)

# 3. Run Hierarchical Clustering
se_hc <- runClustering(se, method = "hierarchical", n_clusters = 3)

# 4. Check Metadata to see what parameters were used
print(metadata(se_km)$clustering_info)




cleanEx()
nameEx("runGSEA")
### * runGSEA

flush(stderr()); flush(stdout())

### Name: runGSEA
### Title: Run Gene Set Enrichment Analysis (GSEA)
### Aliases: runGSEA

### ** Examples

# 1. Setup: Create a mock SummarizedExperiment
library(SummarizedExperiment)

# Create 100 genes
genes <- paste0("Gene", 1:100)
se <- SummarizedExperiment(assays = list(counts = matrix(0, 100, 5)),
                           rowData = data.frame(row.names = genes))

# 2. Simulate Differential Expression Results
# GSEA requires a ranking metric. We will add a "logFC" column to rowData.
# We simulate "Gene1-10" being up-regulated (high logFC)
simulated_logFC <- rnorm(100)
names(simulated_logFC) <- genes
simulated_logFC[1:10] <- simulated_logFC[1:10] + 2 # Strong positive signal

rowData(se)$logFC <- simulated_logFC

# 3. Define Gene Sets
# Pathway A contains the up-regulated genes (Should be enriched)
gene_sets <- list(
  "Pathway_UP" = paste0("Gene", 1:10),
  "Pathway_Random" = paste0("Gene", 50:60)
)

# 4. Run GSEA
# We rank genes by the "logFC" column we created
se <- runGSEA(se, gene_sets, rank_by = "logFC", minSize = 5)

# 5. Inspect Results
results <- metadata(se)$gsea_results
print(head(results))

# Check enrichment score (NES) for Pathway_UP
# It should be positive and significant
subset(results, pathway == "Pathway_UP")




cleanEx()
nameEx("runPCA")
### * runPCA

flush(stderr()); flush(stdout())

### Name: runPCA
### Title: Run Principal Component Analysis (PCA)
### Aliases: runPCA

### ** Examples

# 1. Setup: Create a mock SummarizedExperiment
library(SummarizedExperiment)

# Generate a matrix (1000 genes x 10 samples)
# We add specific variance to the first 50 genes to simulate biological signal
mat <- matrix(rnorm(1000 * 10), nrow = 1000, ncol = 10)
mat[1:50, 1:5] <- mat[1:50, 1:5] + 2 # Shift means for first 5 samples

rownames(mat) <- paste0("Gene", 1:1000)
colnames(mat) <- paste0("Sample", 1:10)

se <- SummarizedExperiment(assays = list(norm_counts = mat))

# 2. Run PCA using the top 100 most variable genes
se_pca <- runPCA(se, n_top = 100, assay_name = "norm_counts")

# 3. Access Results
pca_results <- metadata(se_pca)$PCA

# View Principal Component coordinates (for plotting)
head(pca_results$coords)

# Check variance/standard deviation
print(pca_results$sdev)

# Check how many genes were actually used
print(pca_results$n_top_genes)




### * <FOOTER>
###
cleanEx()
options(digits = 7L)
base::cat("Time elapsed: ", proc.time() - base::get("ptime", pos = 'CheckExEnv'),"\n")
grDevices::dev.off()
###
### Local variables: ***
### mode: outline-minor ***
### outline-regexp: "\\(> \\)?### [*]+" ***
### End: ***
quit('no')
