# Reference Data

This directory is reserved for reference genome and annotation files used in the RNA-seq analysis of *Amaranthus palmeri* and *Amaranthus tuberculatus*.

## Source of data
Reference genome assemblies and annotations were obtained from CoGe:

- *Amaranthus palmeri* — CoGe accession 55760  
- *Amaranthus tuberculatus* — CoGe accession 57896  

These datasets include genome FASTA files, gene annotations (GFF/GTF), and derived protein sequences used for alignment, quantification, and orthology analyses.

## Data availability
Reference files are not included in this repository to avoid duplication of publicly available resources and to minimize repository size. Users should obtain the appropriate versions directly from CoGe:

https://genomevolution.org/coge/

## Notes for reproducibility
The analysis pipeline assumes that:
- genome FASTA files match annotation (GTF/GFF) files used for alignment
- chromosome naming conventions are consistent across files
- annotations have been preprocessed (e.g., formatting harmonization) prior to downstream analysis

## Directory usage
This directory is included to document the expected location of reference data within the pipeline. Users reproducing the analysis should place downloaded genome and annotation files in this directory
 prior to running alignment and downstream steps.
