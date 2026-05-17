# go_analysis.R
# Step 6: GO Enrichment Analysis on genes with GCGC..GCGC motif in their promoters
#
# Prerequisites (install in your Conda environment):
#   mamba install -c bioconda bioconductor-clusterprofiler bioconductor-org.hs.eg.db
#
# Usage: Rscript go_analysis.R
# Input:  hg38_GCGC_target_genes.tsv  (one gene symbol per line, no header)
# Output: hg38_GCGC_GO_results.csv
#         hg38_GCGC_GO_dotplot.pdf

# ── 1. Load libraries ──────────────────────────────────────────────────────────
if (!requireNamespace("clusterProfiler", quietly = TRUE) ||
    !requireNamespace("org.Hs.eg.db",    quietly = TRUE)) {
    stop(
        "Missing required R packages.\n",
        "Please install them in your Conda environment:\n",
        "  mamba install -c bioconda bioconductor-clusterprofiler bioconductor-org.hs.eg.db\n"
    )
}

library(clusterProfiler)
library(org.Hs.eg.db)

# ── 2. Read gene list ──────────────────────────────────────────────────────────
gene_file <- "hg38_GCGC_target_genes.tsv"

if (!file.exists(gene_file)) {
    stop("Input file '", gene_file, "' not found in the current directory.")
}

genes <- read.table(gene_file, sep = "\t", header = FALSE,
                    stringsAsFactors = FALSE)$V1
cat("Loaded", length(genes), "genes for GO enrichment analysis.\n")

# ── 3. GO Enrichment (Biological Process) ─────────────────────────────────────
cat("Running GO enrichment analysis (Biological Process)...\n")

ego <- enrichGO(
    gene          = genes,
    OrgDb         = org.Hs.eg.db,
    keyType       = "SYMBOL",
    ont           = "BP",
    pAdjustMethod = "BH",
    qvalueCutoff  = 0.01
)

# ── 4. Save results and generate dotplot ──────────────────────────────────────
ego_df <- as.data.frame(ego)

if (is.null(ego) || nrow(ego_df) == 0) {
    warning("No significantly enriched GO terms found with the current thresholds.")
    write.csv(data.frame(Message = "No significant results found."),
              "hg38_GCGC_GO_results.csv", row.names = FALSE)
    cat("Empty results written to 'hg38_GCGC_GO_results.csv'.\n")
} else {
    # Save tabular results
    write.csv(ego_df, "hg38_GCGC_GO_results.csv", row.names = FALSE)
    cat("Results saved to 'hg38_GCGC_GO_results.csv'.\n")

    # Generate dotplot PDF
    pdf("hg38_GCGC_GO_dotplot.pdf", height = 8, width = 8)
    print(dotplot(ego, showCategory = 20, font.size = 6))
    dev.off()
    cat("Dotplot saved to 'hg38_GCGC_GO_dotplot.pdf'.\n")
}
