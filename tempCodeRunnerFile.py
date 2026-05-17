# transform.py
# Step 1B: Convert filtered gene annotation TSV to 6-column BED format with TSS coordinates
# Usage: cat filtered.tsv | python transform.py > hg38_tss.bed
#
# Input columns (0-indexed):
#   [4] = chromosome (Ensembl naming, e.g. "1")
#   [5] = strand ("1" for +, "-1" for -)
#   [6] = gene_name (gene symbol)
#   [7] = TSS position (integer)
#
# Output BED columns:
#   chr, tss, tss+1, chr@tss-tss+1|geneName, ., strand

import sys

for line in sys.stdin:
    columns = line.strip('\n').split('\t')
    if len(columns) < 8:
        continue

    chromosome = columns[4]
    strand_val = columns[5]
    gene_name  = columns[6]
    tss_str    = columns[7]

    try:
        tss = int(tss_str)
    except ValueError:
        continue

    col1 = chromosome
    col2 = str(tss)
    col3 = str(tss + 1)
    col4 = f"{col1}@{col2}-{col3}|{gene_name}"
    col5 = "."

    if strand_val == "1":
        col6 = "+"
    elif strand_val == "-1":
        col6 = "-"
    else:
        col6 = "."

    sys.stdout.write("\t".join([col1, col2, col3, col4, col5, col6]) + "\n")
