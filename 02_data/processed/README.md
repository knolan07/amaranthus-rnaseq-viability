# Processed Data

This directory contains gene-level count matrices generated using featureCounts from RNA-seq alignments.

Files:
- palmeri_counts_ref.txt
  Final gene-level count matrix for Amaranthus palmeri.

- tuberc_counts.txt
  Final gene-level count matrix for Amaranthus tuberculatus.

Description:
Counts were generated using featureCounts with gene-level summarization (-t exon -g gene_id), using corrected GTF annotations to ensure consistent gene identifiers.

These matrices were used as input to DESeq2 for differential expression analysis.

Notes:
- Only the final, corrected count matrices are included.
- Earlier intermediate versions of count files are not included.
- Sample metadata required to interpret these matrices is provided in:
  metadata/sample_metadata.csv