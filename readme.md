# RNA-seq Viability Project (Amaranthus)
(https://doi.org/10.5281/zenodo.21053929)

## Overview
This repository contains the RNA-seq analysis pipeline used to identify gene expression patterns associated with seed viability and imbibition in *Amaranthus palmeri* and *Amaranthus tuberculatus*.

The study focuses on:
- constitutively expressed transcripts as candidate viability markers  
- differentially expressed transcripts associated with early imbibition  
- conserved orthologous genes across species  

---

## Data availability
Raw sequencing data are available via:
NCBI BioProject: PRJNA1434464  

Reference genomes and annotations were obtained from CoGe:
- *A. palmeri* (accession 55760)  
- *A. tuberculatus* (accession 57896)  

Reference files are not included in this repository and should be downloaded separately.

---

## Repository structure
01_metadata/       Sample metadata
02_data/           Processed data (raw/reference external)
03_orthology/      Orthogroup mapping files
04_results/        Final analysis outputs
05_figures/        Figures for manuscript
06_scripts/        Analysis scripts
07_manuscript/     Manuscript drafts
08_supplementary/  Supplementary materials



---

## Analysis summary

The RNA-seq analysis pipeline includes:

1. Read preprocessing and quality filtering  
2. Alignment using HISAT2 (reverse-stranded)  
3. Gene-level quantification using featureCounts  
4. Differential expression analysis using DESeq2 with apeglm shrinkage  
5. Cross-species comparison using OrthoFinder  
6. Identification of candidate viability and activation markers  

---

## Reproducibility

- Sample metadata are provided in `01_metadata/sample_metadata.csv`  
- Processed count matrices are available in `02_data/processed/`  
- Differential expression outputs are in `04_results/deseq2/`  
- Final candidate marker tables are provided in `04_results/`  

Scripts in `06_scripts/` reproduce the analysis workflow.

---

## Notes

- Final results used in the manuscript are stored in `04_results/`  
- Figures used in the manuscript are stored in `05_figures/`  
- Raw sequencing data and reference genomes are not stored in this repository  

---

## Author
Kathleen Nolan  
University of Guelph  

---

## License
MIT License
