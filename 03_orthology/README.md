# Orthology Data

This directory contains orthogroup assignments used for cross-species analysis of gene expression.

## Files

- `Orthogroups.tsv`: tab-delimited file mapping genes from *Amaranthus palmeri* and *Amaranthus tuberculatus* into orthogroups.

## Description

Orthogroups were generated using **OrthoFinder (v2.5)** based on predicted protein sequences from both species. Sequence similarity searches were performed using **DIAMOND**, as implemented within OrthoFinder.

Protein FASTA files were derived from genome annotations associated with each species (see `02_data/reference/`).

Orthogroups represent sets of genes inferred to descend from a single gene in the last common ancestor, allowing identification of conserved gene families across species.

## File structure

The `Orthogroups.tsv` file contains:

- One row per orthogroup
- Columns listing gene identifiers from each species
- Multiple gene IDs per cell separated by commas (when applicable)

Each orthogroup may contain:
- one-to-one orthologs  
- one-to-many or many-to-many ortholog relationships  

## Usage

Orthogroup assignments were integrated with DESeq2 differential expression results to identify cross-species conserved transcriptional patterns, including:

- shared up-regulated genes (candidate imbibition markers)
- shared down-regulated genes
- conserved housekeeping genes (candidate viability markers)

Orthogroup IDs were used to merge gene expression results across species and retain only concordant orthologs for downstream analysis.

## Reproducibility

Orthogroups were generated using the RNA-seq pipeline described in: `06_scripts/Linux_script.sh`

Protein sequences used as input are available in: `02_data/reference/`

