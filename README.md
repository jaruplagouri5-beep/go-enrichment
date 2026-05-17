# GO Enrichment Pipeline — NRF1 Motif (GCGC..GCGC) in hg38 Promoters

## What this pipeline does

1. Filters the Ensembl human gene annotation to standard chromosomes (1–22, X, Y)
2. Extracts Transcription Start Sites (TSS) and formats them as a BED file
3. Extends each TSS 500 bp upstream (strand-aware) to define promoter regions
4. Fetches DNA sequences for those promoters from the hg38 reference genome
5. Searches for the NRF1 binding motif `GCGC..GCGC` using EMBOSS `dreg`
6. Maps motif-positive promoters back to gene symbols
7. Runs Gene Ontology (GO) Biological Process enrichment and produces a dotplot

---

## Files in this folder

| File | Purpose |
|---|---|
| `run_pipeline.sh` | **Master script** — runs all 6 steps in order |
| `filter.py` | Step 1A — filter annotation TSV to standard chromosomes |
| `transform.py` | Step 1B — convert filtered TSV to 6-column BED (TSS) |
| `go_analysis.R` | Step 6 — GO enrichment and dotplot generation |
| `hg38.chrom.sizes` | Chromosome size file needed by bedtools slop |

---

## Setup

### 1. Install Miniforge and create the environment

```bash
mamba create -n go_enrichment python=3.12
mamba activate go_enrichment
mamba install -c bioconda emboss bedtools bioconductor-clusterprofiler bioconductor-org.hs.eg.db
```

### 2. Get the required reference files

Place these in the **same folder** as `run_pipeline.sh`:

- `human_gene_annotation.tsv` — download from GitHub repo and gunzip:
  ```bash
  gunzip human_gene_annotation.tsv.gz
  ```
- `hg38.fa` — UCSC hg38 reference genome:
  ```bash
  wget https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz
  gunzip hg38.fa.gz
  samtools faidx hg38.fa   # index required by bedtools getfasta
  ```

`hg38.chrom.sizes` is already included in this folder.

---

## Running the pipeline

```bash
mamba activate go_enrichment
chmod +x run_pipeline.sh
./run_pipeline.sh
```

The script prints progress for each step and exits immediately if any step fails (`set -euo pipefail`).

---

## Outputs

| File | Description |
|---|---|
| `filtered.tsv` | Annotation filtered to standard chromosomes |
| `hg38_tss.bed` | TSS BED file (Ensembl chr names) |
| `hg38_tss_chr.bed` | TSS BED file (UCSC chr names with "chr" prefix) |
| `hg38_promoters_500bp.bed` | 500 bp promoter regions |
| `hg38_promoters_500bp.fa` | FASTA sequences of all promoters |
| `hg38_promoters_500bp_GCGC_hits.txt` | Raw dreg motif search output |
| `hit_coords.txt` | Coordinates of promoters with ≥1 motif hit |
| `hg38_GCGC_target_genes.tsv` | Final gene list (one symbol per line) |
| `hg38_GCGC_GO_results.csv` | Enriched GO:BP terms with statistics |
| `hg38_GCGC_GO_dotplot.pdf` | Dotplot of top 20 enriched GO terms |

---

## BED format notes

The 4th column of all BED files uses the format `Chr@Start-End|GeneName`, e.g.:

```
chr1    11869   11870   chr1@11869-11870|DDX11L2    .   +
```

This encodes the original TSS coordinates alongside the gene symbol so they survive through `bedtools slop` and `getfasta -name`.

---

## Motif

The motif `GCGC..GCGC` is an NRF1 (Nuclear Respiratory Factor 1) binding sequence.
The dots represent any two nucleotides. NRF1 regulates genes involved in mitochondrial
biogenesis and oxidative phosphorylation, so enriched GO terms in the output typically
include metabolic and mitochondria-related biological processes.
