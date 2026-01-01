# ==============================================================================
# MODULE: Pathway Enrichment (GSEA/ORA)
# Purpose: Interpret the biological meaning of clusters using Over-Representation Analysis.
# ==============================================================================
# Solve "no visible binding for global variable" notes
if(getRversion() >= "2.15.1")  utils::globalVariables(c("Expression", "SampleID", "logFC", "pval", "Status", "Gene"))
#' Run Cluster Enrichment Analysis (ORA)
#'
#' Performs an Over-Representation Analysis (Hypergeometric Test) to find
#' biological pathways enriched in each gene cluster. This is a vectorized
#' equivalent of the one-sided Fisher's Exact Test.
#'
#' @details
#' **ID Matching & Auto-Fix:**
#' The function automatically checks if the object's row names match the identifiers
#' in \code{gene_sets}. If the overlap is poor (<5%) but a column in \code{rowData(se)}
#' provides a better match (>20%), the function will automatically swap the row names
#' to perform the analysis. This handles common cases where data uses Ensembl IDs
#' but pathways use Gene Symbols.
#'
#' @param se A clustered \code{\link[SummarizedExperiment]{SummarizedExperiment}} object.
#'   Must contain a \code{"Cluster"} column in \code{rowData}.
#' @param gene_sets A named list of character vectors. Each vector represents a
#'   pathway and contains the gene IDs belonging to it.
#' @param background_genes Character vector. The universe of genes to test against.
#'   Default is all genes in \code{se}.
#' @param p_adj_cutoff Numeric. Adjusted p-value cutoff (BH method) for significance.
#'   Default 0.05.
#'
#' @return The \code{se} object with a \code{data.frame} of enrichment results
#'   stored in \code{metadata(se)$enrichment_results}. The data frame contains:
#'   \itemize{
#'     \item \code{Cluster}: The cluster ID.
#'     \item \code{Pathway}: The name of the enriched pathway.
#'     \item \code{Hits}: Number of cluster genes in the pathway.
#'     \item \code{Pathway_Size}: Total number of genes in the pathway (inside the universe).
#'     \item \code{P_Value}: Raw hypergeometric p-value.
#'     \item \code{Adj_P_Value}: Benjamini-Hochberg adjusted p-value.
#'     \item \code{Odds_Ratio}: Strength of the association.
#'   }
#'
#' @examples
#' # 1. Setup: Create a mock SummarizedExperiment
#' library(SummarizedExperiment)
#'
#' # Create 100 genes
#' genes <- paste0("Gene", 1:100)
#' mat <- matrix(rnorm(1000), nrow = 100, ncol = 10)
#' rownames(mat) <- genes
#' colnames(mat) <- paste0("S", 1:10)
#'
#' se <- SummarizedExperiment(assays = list(norm_counts = mat))
#'
#' # 2. Simulate Clustering Results (Assign genes to 2 clusters)
#' # Gene1-10 are in Cluster "C1", Gene11-20 in "C2", rest are unclustered
#' clusters <- rep(NA, 100)
#' clusters[1:10] <- "C1"
#' clusters[11:20] <- "C2"
#' rowData(se)$Cluster <- clusters
#'
#' # 3. Define Pathways (Gene Sets)
#' # Pathway A contains genes 1-5 (Enriched in C1)
#' # Pathway B contains genes 15-25 (Enriched in C2)
#' gene_sets <- list(
#'   "Pathway_A" = paste0("Gene", 1:5),
#'   "Pathway_B" = paste0("Gene", 15:25),
#'   "Pathway_C" = paste0("Gene", 80:90) # Noise
#' )
#'
#' # 4. Run Enrichment (Scenario: IDs match perfectly)
#' se <- runClusterEnrichment(se, gene_sets)
#'
#' # Check results
#' print(metadata(se)$enrichment_results)
#'
#' @importFrom SummarizedExperiment rowData
#' @importFrom S4Vectors metadata metadata<-
#' @importFrom stats phyper p.adjust
#' @export
runClusterEnrichment <- function(se, gene_sets, background_genes = NULL, p_adj_cutoff = 0.05) {

  if (!"Cluster" %in% colnames(SummarizedExperiment::rowData(se))) {
    stop("No clusters found. Run runClustering() first.")
  }

  if (!is.list(gene_sets) || is.null(names(gene_sets))) {
    stop("'gene_sets' must be a named list of gene vectors.")
  }

  # ============================================================================
  # SMART AUTO-FIX: CONTENT-BASED MAPPING (No Assumptions)
  # ============================================================================

  # 1. Get the target universe (All genes in the provided pathways)
  pathway_universe <- unique(unlist(gene_sets))

  # 2. Check overlap of CURRENT rownames
  current_ids <- rownames(se)
  current_matches <- sum(current_ids %in% pathway_universe)
  current_rate <- current_matches / length(current_ids)

  # If the match rate is terrible (< 5%), scan rowData for a better column
  if (current_rate < 0.05) {

    rd <- SummarizedExperiment::rowData(se)

    # Identify character/factor columns using vapply
    candidate_cols <- names(rd)[vapply(rd, function(x) is.character(x) || is.factor(x),
                                       FUN.VALUE = logical(1))]

    # Calculate match rates for all candidates at once
    rates <- vapply(candidate_cols, function(col) {
      vals <- as.character(rd[[col]])
      # Sum overlap and divide by total length to get rate
      sum(vals %in% pathway_universe, na.rm = TRUE) / length(vals)
    }, FUN.VALUE = numeric(1))

    # Id the best column based on the maximum rate
    if (length(rates) > 0 && any(rates > 0)) {
      best_col <- names(which.max(rates))
      best_rate <- max(rates)
    } else {
      best_col <- NULL
      best_rate <- 0
    }

    # SWAP IF BETTER: If theres a column that is significantly better (> 20%)
    if (!is.null(best_col) && best_rate > 0.20) {
      message(sprintf("Auto-fixing IDs: Current rownames overlap %.1f%%. Swapping with rowData column '%s' (Match: %.1f%%).",
                      current_rate * 100, best_col, best_rate * 100))

      new_ids <- rd[[best_col]]

      # Fallback for NAs
      use_orig <- is.na(new_ids) | new_ids == ""
      new_ids[use_orig] <- current_ids[use_orig]

      # Force Uniqueness (Microarrays often map multiple probes to one gene)
      rownames(se) <- make.unique(as.character(new_ids))

      # Update background genes to match the new rownames
      if (is.null(background_genes)) background_genes <- rownames(se)
    }
  }
  # ============================================================================

  # 3. Define Universe (Background)
  if (is.null(background_genes)) {
    background_genes <- rownames(se)
  }
  background_genes <- unique(background_genes)
  universe_count <- length(background_genes)

  # 4. Filter gene sets to Universe
  gene_sets <- lapply(gene_sets, intersect, background_genes)
  gene_sets <- gene_sets[lengths(gene_sets) > 0]

  if (length(gene_sets) == 0) {
    stop("No genes from 'gene_sets' found in the background universe. \n",
         "Debug: Rownames look like '", head(rownames(se),1),
         "' but Pathways contain '", head(pathway_universe, 1), "'.")
  }

  pathway_counts <- lengths(gene_sets)

  # 5. Prepare Clusters
  rd <- SummarizedExperiment::rowData(se)
  valid_genes <- rownames(rd)[!is.na(rd$Cluster) & rd$Cluster != "0"]
  valid_genes <- intersect(valid_genes, background_genes)

  cluster_map <- split(valid_genes, rd[valid_genes, "Cluster"])

  message(sprintf("Running enrichment on %d clusters against %d pathways...",
                  length(cluster_map), length(gene_sets)))

  # 6. Run Hypergeometric Test
  results_list <- lapply(names(cluster_map), function(cid) {

    cluster_genes <- cluster_map[[cid]]
    cluster_size <- length(cluster_genes)

    hits <- vapply(gene_sets, function(gs) length(intersect(cluster_genes, gs)), integer(1))
    keep_idx <- which(hits > 0)

    if (length(keep_idx) == 0) return(NULL)

    active_hits <- hits[keep_idx]
    active_m <- pathway_counts[keep_idx]
    active_pathways <- names(active_hits)

    pvals <- stats::phyper(q = active_hits - 1,
                           m = active_m,
                           n = universe_count - active_m,
                           k = cluster_size,
                           lower.tail = FALSE)

    a <- active_hits
    b <- cluster_size - a
    c <- active_m - a
    d <- universe_count - active_m - b
    odds_ratio <- (a * d) / (b * c)

    data.frame(
      Cluster = cid,
      Pathway = active_pathways,
      Hits = active_hits,
      Pathway_Size = active_m,
      P_Value = pvals,
      Odds_Ratio = round(odds_ratio, 2),
      stringsAsFactors = FALSE
    )
  })

  # 7. Compile
  results_list <- Filter(Negate(is.null), results_list)

  if (length(results_list) == 0) {
    warning("No significant overlap found between clusters and gene sets.")
    meta <- S4Vectors::metadata(se)
    meta$enrichment_results <- data.frame()
    S4Vectors::metadata(se) <- meta
    return(se)
  }

  full_table <- do.call(rbind, results_list)
  full_table$Adj_P_Value <- stats::p.adjust(full_table$P_Value, method = "BH")
  full_table <- full_table[order(full_table$Adj_P_Value), ]
  sig_table <- full_table[full_table$Adj_P_Value < p_adj_cutoff, ]

  meta <- S4Vectors::metadata(se)
  meta$enrichment_results <- sig_table
  S4Vectors::metadata(se) <- meta

  message(sprintf("Enrichment complete. %d significant associations found.", nrow(sig_table)))
  return(se)
}

#' Fetch Gene Sets from MSigDB
#'
#' Automatically retrieves gene sets (pathways) for Gemma-supported species from
#' the Molecular Signatures Database (MSigDB). Handles common name mapping
#' (e.g., "mouse" -> "Mus musculus") automatically.
#'
#' @param species Character string. The species name. Case-insensitive shortcuts:
#'   \itemize{
#'     \item \code{"human"}, \code{"hs"} -> "Homo sapiens"
#'     \item \code{"mouse"}, \code{"mm"} -> "Mus musculus"
#'     \item \code{"rat"}, \code{"rn"} -> "Rattus norvegicus"
#'   }
#'   Also accepts full scientific names supported by \code{\link[msigdbr]{msigdbr}}.
#' @param category Character string. MSigDB category (e.g., "H", "C2", "C5").
#'   Default is "H" (Hallmark).
#' @param subcategory Optional character string. MSigDB subcategory (e.g., "GO:BP", "GO:MF").
#'
#' @return A named list where names are pathway IDs/names and values are character
#'   vectors of gene symbols. Compatible with \code{\link{runClusterEnrichment}}.
#'
#' @examples
#' # 1. Basic Usage: Get Hallmark Pathways for Human
#' h_sets <- fetchGeneSets(species = "human", category = "H")
#' head(names(h_sets))
#'
#' # 2. Advanced Usage: Get Gene Ontology (Biological Process) for Mouse
#' # C5 = Ontology Gene Sets
#' # GO:BP = Biological Process
#' go_sets <- fetchGeneSets(species = "mouse",
#'                          category = "C5",
#'                          subcategory = "GO:BP")
#'
#' # 3. Integration with Analysis Pipeline
#' # se <- runClusterEnrichment(se, gene_sets = h_sets)
#'
#' @importFrom msigdbr msigdbr
#' @export
fetchGeneSets <- function(species = "human", category = "H", subcategory = NULL) {

  # 1. Sanitize Species Input
  species_lower <- tolower(species)
  species_map <- c(
    "human" = "Homo sapiens", "hs" = "Homo sapiens", "homo sapiens" = "Homo sapiens",
    "mouse" = "Mus musculus", "mm" = "Mus musculus", "mus musculus" = "Mus musculus",
    "rat"   = "Rattus norvegicus", "rn" = "Rattus norvegicus", "rattus norvegicus" = "Rattus norvegicus"
  )

  if (species_lower %in% names(species_map)) {
    target_species <- species_map[[species_lower]]
  } else {
    target_species <- paste0(toupper(substr(species, 1, 1)), substr(species, 2, nchar(species)))
  }

  message(sprintf("Fetching %s gene sets for '%s' from MSigDB...", category, target_species))

  # 2. Fetch from MSigDB
  # Map to modern msigdbr arguments (collection/subcollection)
  df <- tryCatch({
    msigdbr::msigdbr(
      species = target_species,
      collection = category,
      subcollection = subcategory
    )
  }, error = function(e) {
    stop(sprintf("Error fetching gene sets: %s", e$message))
  })

  if (nrow(df) == 0) {
    stop("No gene sets found. Check your category/subcategory selection.")
  }

  # 3. Format as Named List
  gene_list <- split(df$gene_symbol, df$gs_name)
  message(sprintf("Retrieved %d pathways for %s.", length(gene_list), target_species))

  return(gene_list)
}

#' Plot Enrichment Dot Plot
#'
#' Visualises the top enriched pathways for each cluster using a dot plot.
#'
#' @param se A \code{\link[SummarizedExperiment]{SummarizedExperiment}} object containing
#'   enrichment results in its metadata.
#' @param n_top Integer. Number of top pathways to show per cluster. Default is 5.
#' @param max_char Integer. Maximum character length for pathway names before
#'   truncation. Default is 50.
#'
#' @return A \code{\link[ggplot2]{ggplot}} object.
#'
#' @examples
#' # 1. Setup: Create a mock SummarizedExperiment
#' library(SummarizedExperiment)
#' library(ggplot2)
#'
#' se <- SummarizedExperiment()
#'
#' # 2. Mock Enrichment Results
#' # Typically generated by runClusterEnrichment()
#' # We create a dummy table for 2 clusters
#' mock_res <- data.frame(
#'   Cluster = c(rep("C1", 3), rep("C2", 3)),
#'   Pathway = c(
#'     "HALLMARK_GLYCOLYSIS", "HALLMARK_HYPOXIA", "HALLMARK_APOPTOSIS",
#'     "HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT", "HALLMARK_MITOTIC_SPINDLE"
#'   ),
#'   Hits = c(15, 12, 10, 20, 18, 14),
#'   Adj_P_Value = c(1e-5, 1e-4, 0.01, 1e-8, 1e-6, 0.001),
#'   stringsAsFactors = FALSE
#' )
#'
#' # Store in metadata (where the function expects it)
#' metadata(se)$enrichment_results <- mock_res
#'
#' # 3. Generate Plot
#' # Shows top 3 pathways per cluster
#' p <- plotEnrichment(se, n_top = 3)
#' print(p)
#'
#' @import ggplot2
#' @importFrom S4Vectors metadata
#' @importFrom rlang .data
#' @importFrom utils head
#' @export
plotEnrichment <- function(se, n_top = 5, max_char = 50) {

  # 1. Retrieve Data
  res <- S4Vectors::metadata(se)$enrichment_results

  if (is.null(res) || nrow(res) == 0) {
    stop("No significant enrichment results found. Run runClusterEnrichment() first.")
  }

  # 2. Select Top Pathways per Cluster
  res_split <- split(res, res$Cluster)

  top_res <- do.call(rbind, lapply(res_split, function(df) {
    df <- df[order(df$Adj_P_Value), ]
    utils::head(df, n_top)
  }))

  # 3. Format Data for Plotting
  # Truncate long names
  if (!is.null(max_char)) {
    top_res$Pathway <- ifelse(
      nchar(top_res$Pathway) > max_char,
      paste0(substr(top_res$Pathway, 1, max_char), "..."),
      top_res$Pathway
    )
  }

  # Factorize Pathway to lock order by Cluster + Significance
  top_res <- top_res[order(top_res$Cluster, top_res$Adj_P_Value), ]
  top_res$Pathway <- factor(top_res$Pathway, levels = unique(top_res$Pathway))

  # 4. Render Plot
  ggplot2::ggplot(top_res, ggplot2::aes(x = .data$Cluster, y = .data$Pathway,
                                        size = .data$Hits, color = -log10(.data$Adj_P_Value))) +
    ggplot2::geom_point(alpha = 0.8) +
    ggplot2::scale_color_gradient(low = "blue", high = "red") +
    ggplot2::theme_bw() +
    ggplot2::labs(
      title = "Cluster Pathway Enrichment",
      subtitle = sprintf("Top %d pathways per cluster", n_top),
      x = "Cluster",
      y = NULL,
      color = "-Log10 Adj. P",
      size = "Gene Hits"
    ) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(color = "black", face = "bold"),
      axis.text.y = ggplot2::element_text(size = 9),
      panel.grid.minor = ggplot2::element_blank()
    )
}


#' Read GMT File (Legacy Support)
#'
#' Helper to load gene sets from a Broad Institute .gmt file. Useful for
#' using custom signatures or when internet access for \code{msigdbr} is unavailable.
#'
#' @param file_path Character. Path to the .gmt file.
#'
#' @return A named list of character vectors, where names are pathway IDs and
#'   values are gene symbols.
#'
#' @examples
#' # 1. Create a dummy GMT file for demonstration
#' # Format: Name <tab> Description <tab> Gene1 <tab> Gene2 ...
#' lines <- c(
#'   "PATHWAY_A\thttp://desc\tGene1\tGene2\tGene3",
#'   "PATHWAY_B\thttp://desc\tGene4\tGene5"
#' )
#'
#' temp_gmt <- tempfile(fileext = ".gmt")
#' writeLines(lines, temp_gmt)
#'
#' # 2. Read the file
#' gene_sets <- readGMT(temp_gmt)
#'
#' # 3. Inspect the result
#' print(names(gene_sets))
#' # [1] "PATHWAY_A" "PATHWAY_B"
#'
#' print(gene_sets$PATHWAY_A)
#' # [1] "Gene1" "Gene2" "Gene3"
#'
#' # Cleanup
#' unlink(temp_gmt)
#'
#' @export
readGMT <- function(file_path) {
  if (!file.exists(file_path)) {
    stop(sprintf("File '%s' not found.", file_path))
  }

  lines <- readLines(file_path)
  gene_sets <- list()

  for (i in seq_along(lines)) {
    line <- lines[[i]]
    # Skip empty lines
    if (nchar(trimws(line)) == 0) next

    parts <- strsplit(line, "\t")[[1]]

    # Standard GMT: Name \t Description \t Gene1 \t Gene2 ...
    if (length(parts) < 3) {
      warning(sprintf("Skipping line %d: Format requires at least Name, Description, and 1 Gene.", i))
      next
    }

    pathway_name <- parts[1]
    # parts[2] is description/link
    genes <- parts[3:length(parts)]

    # Remove any empty strings
    genes <- genes[genes != ""]

    gene_sets[[pathway_name]] <- genes
  }

  message(sprintf("Loaded %d gene sets from %s", length(gene_sets), basename(file_path)))
  return(gene_sets)
}

#' Run Gene Set Enrichment Analysis (GSEA)
#'
#' Performs Gene Set Enrichment Analysis (GSEA) on a ranked list of genes.
#' Genes are ranked based on a user-specified column from the \code{rowData}.
#'
#' @param se A \code{\link[SummarizedExperiment]{SummarizedExperiment}} object.
#' @param gene_sets A named list of character vectors (pathways),
#'   typically from \code{\link{fetchGeneSets}}.
#' @param rank_by Character string. Column name in \code{rowData(se)} to use
#'   for ranking (e.g., "logFC").
#' @param minSize Numeric. Minimum size of a gene set to be analyzed. Default 1.
#' @param maxSize Numeric. Maximum size of a gene set to be analyzed. Default 500.
#'
#' @return The \code{se} object with GSEA results stored in
#'   \code{metadata(se)$gsea_results}.
#'
#' @examples
#' # 1. Setup: Create a mock SummarizedExperiment
#' library(SummarizedExperiment)
#'
#' # Create 100 genes
#' genes <- paste0("Gene", 1:100)
#' se <- SummarizedExperiment(assays = list(counts = matrix(0, 100, 5)),
#'                            rowData = data.frame(row.names = genes))
#'
#' # 2. Simulate Differential Expression Results
#' # GSEA requires a ranking metric. We will add a "logFC" column to rowData.
#' # We simulate "Gene1-10" being up-regulated (high logFC)
#' simulated_logFC <- rnorm(100)
#' names(simulated_logFC) <- genes
#' simulated_logFC[1:10] <- simulated_logFC[1:10] + 2 # Strong positive signal
#'
#' rowData(se)$logFC <- simulated_logFC
#'
#' # 3. Define Gene Sets
#' # Pathway A contains the up-regulated genes (Should be enriched)
#' gene_sets <- list(
#'   "Pathway_UP" = paste0("Gene", 1:10),
#'   "Pathway_Random" = paste0("Gene", 50:60)
#' )
#'
#' # 4. Run GSEA
#' # We rank genes by the "logFC" column we created
#' se <- runGSEA(se, gene_sets, rank_by = "logFC", minSize = 5)
#'
#' # 5. Inspect Results
#' results <- metadata(se)$gsea_results
#' print(head(results))
#'
#' # Check enrichment score (NES) for Pathway_UP
#' # It should be positive and significant
#' subset(results, pathway == "Pathway_UP")
#'
#' @importFrom fgsea fgsea
#' @importFrom SummarizedExperiment rowData
#' @importFrom S4Vectors metadata metadata<-
#' @export
runGSEA <- function(se, gene_sets, rank_by = "logFC", minSize = 1, maxSize = 500) {

  if (!rank_by %in% colnames(SummarizedExperiment::rowData(se))) {
    stop(sprintf("Ranking column '%s' not found in rowData.", rank_by))
  }

  # 1. Prepare Ranks
  rd <- as.data.frame(SummarizedExperiment::rowData(se))
  ranks <- rd[[rank_by]]
  names(ranks) <- rownames(rd)

  # Remove NAs before sorting for fgsea
  ranks <- ranks[!is.na(ranks)]
  ranks <- sort(ranks, decreasing = TRUE)

  # Run fgsea
  message(sprintf("Running GSEA ranked by %s...", rank_by))
  gsea_res <- fgsea::fgsea(pathways = gene_sets,
                           stats = ranks,
                           minSize = minSize,
                           maxSize = maxSize)

  # Store in Metadata
  res_df <- as.data.frame(gsea_res)
  meta <- S4Vectors::metadata(se)
  meta$gsea_results <- res_df
  S4Vectors::metadata(se) <- meta

  return(se)
}

#' Plot GSEA Running Score
#'
#' Visualizes the GSEA enrichment plot (random walk) for a specific pathway.
#' This wrapper extracts the ranking metric from the \code{SummarizedExperiment}
#' object and passes it to \code{\link[fgsea]{plotEnrichment}}.
#'
#' @param se A \code{\link[SummarizedExperiment]{SummarizedExperiment}} object.
#'   Must contain the ranking metric in \code{rowData}.
#' @param pathway_name Character string. The specific name of the pathway to plot
#'   (must match a name in \code{gene_sets}).
#' @param gene_sets A named list of character vectors (pathways).
#' @param rank_by Character string. The column name in \code{rowData(se)} used
#'   to rank the genes. Default is \code{"logFC"}.
#'
#' @return A \code{\link[ggplot2]{ggplot}} object.
#'
#' @examples
#' # 1. Setup: Create a mock SummarizedExperiment
#' library(SummarizedExperiment)
#' library(ggplot2)
#'
#' # Create 100 genes and a "logFC" ranking metric
#' genes <- paste0("Gene", 1:100)
#' rd <- data.frame(logFC = rnorm(100), row.names = genes)
#'
#' # Inject signal: Make Gene1-10 highly positive
#' rd$logFC[1:10] <- rd$logFC[1:10] + 3
#'
#' se <- SummarizedExperiment(rowData = rd)
#'
#' # 2. Define Gene Sets
#' # Pathway A contains the upregulated genes
#' my_gene_sets <- list(
#'   "Pathway_A" = paste0("Gene", 1:10),
#'   "Pathway_B" = paste0("Gene", 80:90)
#' )
#'
#' # 3. Plot GSEA Running Score
#' # Note: We explicitly pass the gene sets used for the analysis
#' p <- plotGSEA(se, pathway_name = "Pathway_A", gene_sets = my_gene_sets, rank_by = "logFC")
#'
#' print(p)
#'
#' @importFrom fgsea plotEnrichment
#' @importFrom SummarizedExperiment rowData
#' @importFrom ggplot2 labs
#' @export
plotGSEA <- function(se, pathway_name, gene_sets, rank_by = "logFC") {

  # 1. Validation
  if (!rank_by %in% colnames(SummarizedExperiment::rowData(se))) {
    stop(sprintf("Ranking column '%s' not found in rowData.", rank_by))
  }

  if (!pathway_name %in% names(gene_sets)) {
    stop(sprintf("Pathway '%s' not found in the provided gene_sets list.", pathway_name))
  }

  # 2. Extract and Prepare Ranks
  # fgsea requires a named numeric vector, sorted descending, with no NAs
  rd <- as.data.frame(SummarizedExperiment::rowData(se))
  ranks <- rd[[rank_by]]
  names(ranks) <- rownames(rd)

  ranks <- ranks[!is.na(ranks)]
  ranks <- sort(ranks, decreasing = TRUE)

  # 3. Plot
  # Extract the gene vector for the pathway
  pathway_genes <- gene_sets[[pathway_name]]

  p <- fgsea::plotEnrichment(pathway = pathway_genes, stats = ranks) +
    ggplot2::labs(title = pathway_name,
                  subtitle = paste("Ranked by", rank_by))

  return(p)
}
