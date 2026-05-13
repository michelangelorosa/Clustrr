# Clustrr: Systematic Analysis and Clustering of Gene Expression Data

## Overview

`Clustrr` provides a structured, reproducible pipeline for the end-to-end analysis of transcriptomic data. Designed to integrate within the Bioconductor `SummarizedExperiment` framework, the package facilitates the systematic transition from raw expression matrices to biological data analysis. It is particularly suited for those requiring a methodology for normalisation, automated clustering and comprehensive pathway enrichment analysis.

## Logical and Biological Flow

The `Clustrr` architecture is a sequential pipeline that mirrors the natural progression of a bioinformatics enquiry. It addresses mathematical standardisation (the logical flow) and the extraction of mechanistic insights (the biological flow).

### Phase 1: Data Acquisition and Structural Standardisation

* **Logical Flow:** The pipeline accepts raw flat files or interfaces directly with the Gemma REST API to retrieve curated datasets (e.g., GEO accessions). Data and metadata are unified into a `SummarizedExperiment` object, ensuring dimension matching and structural integrity.
* **Biological Flow:** Raw read counts and patient/sample clinical covariates are collated, providing the foundational matrix of the biological states under investigation.

### Phase 2: Normalisation and Quality Control

* **Logical Flow:** Implements normalisation algorithms (TMM, CPM, DESeq2, Quantile). Concurrent exploratory functions compute variance thresholds and deploy PCA-based Euclidean distance metrics to detect and flag statistical outliers (`detectOutlierSamples`).
* **Biological Flow:** Mitigates technical artefacts, library depth discrepancies and batch effects.
* 
### Phase 3: Unsupervised Machine Learning and Module Identification

* **Logical Flow:** Applies advanced clustering algorithms—partitioning (K-means), agglomerative (Hierarchical) or density-based (DBSCAN)—to partition genes based on multidimensional distance metrics.
* **Biological Flow:** Identifies cohorts of co-expressed genes. These co-expressed modules typically represent genes that share common regulatory networks, transcription factor binding sites, or broader functional mandates within the cell.

### Phase 4: Functional Interpretation

* **Logical Flow:** Executes Over-Representation Analysis (ORA) via hypergeometric testing on discrete clusters and Gene Set Enrichment Analysis (GSEA) on ranked lists (e.g., using $\log_2$ Fold Change). Automatically retrieves MSigDB metadata.
* **Biological Flow:** Translates abstract mathematical groupings into defined phenotypic and mechanistic paradigms. For instance, determining whether a cluster of 500 genes represents an activated 'Interferon Gamma Response' or suppressed 'Oxidative Phosphorylation' during a pathological state such as septic shock.

## Installation

Ensure Bioconductor is installed prior to package installation.

```R
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

# Install dependencies
BiocManager::install(c("SummarizedExperiment", "Biobase", "edgeR", "DESeq2", "limma", "msigdbr", "fgsea"))

# Install Clustrr from repository (replace with appropriate devtools/remotes command once hosted)
# remotes::install_github("repository/Clustrr")

```

## Quick Start: Transcriptomic Pipeline

The following example demonstrates the primary analytical workflow, from retrieval of a septic shock dataset to functional enrichment, using a pipe-friendly architecture.

```R
library(Clustrr)
library(SummarizedExperiment)
library(magrittr)

set.seed(4607)

# Execute the automated pipeline
se_pipeline <- loadExpressionData(
    geo_accession = "GSE4607", 
    filter_outliers = TRUE, 
    min_var = 0.1
  ) %>%
  normaliseData(
    method = "None", # Gemma data is pre-normalised; use TMM/CPM for raw counts
    log = FALSE
  ) %>%
  runClustering(
    method = "kmeans", 
    n_clusters = 2
  ) %>%
  runClusterEnrichment(
    gene_sets = fetchGeneSets("human", "H") # Fetch Hallmark pathways
  )

# Review the pathway enrichment results
head(metadata(se_pipeline)$enrichment_results)

```

## Core Functionality

### 1. Preprocessing and Normalisation

* `loadExpressionData()`: Smart data ingestion from local files, Gemma R API, or existing `ExpressionSet` objects.
* `normaliseData()`: Robust scaling using TMM, CPM, Quantile, or DESeq2 methodologies.
* `detectOutlierSamples()`: Rigorous PCA-based anomaly detection based on standard deviation thresholds.

### 2. Exploratory Data Analysis (EDA)

* `plotClustrrPCA()`: Principal Component Analysis visualisation with metadata overlay.
* `plotDataDistribution()`: Density and boxplot generation for quality control of the normalisation strategy.
* `plotExploratoryHeatmap()`: Row-standardised variance heatmaps for top differentially expressed features.

### 3. Clustering Architecture

* `runClustering()`: Extensible clustering framework (`kmeans`, `hierarchical`, `dbscan`).
* `plotClusterHeatmap()`: Annotated visualisation of clustered gene modules.
* `plotGeneDendrogram()`: Tree reconstruction for Ward.D2 hierarchical clustering.

### 4. Differential Expression & Enrichment

* `runClusterEnrichment()`: Vectorised Fisher's Exact Test / ORA for pathway analysis.
* `runGSEA()`: Robust execution of the GSEA algorithm using continuous ranking metrics.
* `fetchGeneSets()`: Automated MSigDB integration for multiple species.
* `plotVolcano()`, `plotEnrichment()`, `plotGSEA()`: Publication-ready `ggplot2` visualisations of statistical outputs.

## License

This software is released under the General Public License (GPL-3).
