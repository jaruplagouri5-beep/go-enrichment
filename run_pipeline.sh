#!/usr/bin/env bash
# run_pipeline.sh
# Complete NRF1 promoter motif → GO enrichment pipeline (hg38)
#
# PREREQUISITES
# -------------
#   conda activate go_enrichment
#   mamba install -c bioconda emboss bedtools bioconductor-clusterprofiler bioconductor-org.hs.eg.db
#
# REQUIRED INPUT FILES (place in same directory as this script)
#   human_gene_annotation.tsv   – Ensembl human gene annotation (gunzip .tsv.gz first)
#   hg38.fa                     – Reference genome (UCSC hg38, gunzip hg38.fa.gz first)
#   hg38.chrom.sizes            – Chromosome sizes (already provided)
#
# OUTPUTS
#   hg38_GCGC_GO_results.csv    – Enriched GO:BP terms (table)
#   hg38_GCGC_GO_dotplot.pdf    – Dotplot of top 20 enriched terms

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

echo "=========================================="
echo " NRF1 Promoter Motif → GO Enrichment"
echo "=========================================="

# ── STEP 1A: Filter annotation to standard chromosomes ──────────────────────
echo ""
echo "[Step 1A] Filtering annotation to chromosomes 1-22, X, Y..."
cat human_gene_annotation.tsv | python filter.py > filtered.tsv
echo "  → filtered.tsv ($(wc -l < filtered.tsv) transcripts retained)"

# ── STEP 1B: Convert to BED (TSS coordinates) ───────────────────────────────
echo ""
echo "[Step 1B] Converting to BED format (TSS coordinates)..."
cat filtered.tsv | python transform.py > hg38_tss.bed
echo "  → hg38_tss.bed ($(wc -l < hg38_tss.bed) entries)"

# ── STEP 2A: Add chr prefix (Ensembl → UCSC chromosome names) ───────────────
echo ""
echo "[Step 2A] Adding 'chr' prefix to chromosome names..."
awk 'BEGIN{FS="\t"; OFS="\t"} {$1 = "chr"$1; print $0}' \
    hg38_tss.bed > hg38_tss_chr.bed
echo "  → hg38_tss_chr.bed"

# ── STEP 2B: Extend TSS upstream 500 bp (strand-aware) ──────────────────────
echo ""
echo "[Step 2B] Extending TSS coordinates 500 bp upstream (strand-aware)..."
bedtools slop \
    -i hg38_tss_chr.bed \
    -g hg38.chrom.sizes \
    -l 500 \
    -r 0 \
    -s \
    > hg38_promoters_500bp.bed
echo "  → hg38_promoters_500bp.bed ($(wc -l < hg38_promoters_500bp.bed) promoters)"

# ── STEP 3: Extract promoter sequences ──────────────────────────────────────
echo ""
echo "[Step 3] Extracting promoter sequences from hg38.fa..."
bedtools getfasta \
    -fi hg38.fa \
    -bed hg38_promoters_500bp.bed \
    -fo hg38_promoters_500bp.fa \
    -name
echo "  → hg38_promoters_500bp.fa"

# ── STEP 4: Search for NRF1 motif GCGC..GCGC ────────────────────────────────
echo ""
echo "[Step 4] Searching for NRF1 motif 'GCGC..GCGC' with dreg..."
dreg \
    -sequence hg38_promoters_500bp.fa \
    -pattern "GCGC..GCGC" \
    -outfile hg38_promoters_500bp_GCGC_hits.txt
echo "  → hg38_promoters_500bp_GCGC_hits.txt"

# ── STEP 5A: Extract coordinates of positive hits ────────────────────────────
echo ""
echo "[Step 5A] Extracting sequences with HitCount > 0..."
awk '/Sequence:/ {seq=$3} /HitCount:/ {if ($3 > 0) print seq}' \
    hg38_promoters_500bp_GCGC_hits.txt > hit_coords.txt
echo "  → hit_coords.txt ($(wc -l < hit_coords.txt) sequences with hits)"

# ── STEP 5B: Map back to gene symbols ────────────────────────────────────────
echo ""
echo "[Step 5B] Mapping hit coordinates back to gene symbols..."
awk 'NR==FNR {hits[$1]=1; next}
     {coord=$2"-"$3; if (coord in hits) print $4}' \
    hit_coords.txt hg38_promoters_500bp.bed \
    | cut -d'|' -f2 \
    | sort -u \
    > hg38_GCGC_target_genes.tsv
echo "  → hg38_GCGC_target_genes.tsv ($(wc -l < hg38_GCGC_target_genes.tsv) unique genes)"

# ── STEP 6: GO Enrichment Analysis ──────────────────────────────────────────
echo ""
echo "[Step 6] Running GO enrichment analysis in R..."
Rscript go_analysis.R
echo "  → hg38_GCGC_GO_results.csv"
echo "  → hg38_GCGC_GO_dotplot.pdf"

echo ""
echo "=========================================="
echo " Pipeline complete!"
echo "=========================================="
