# Cross-Species Results

This directory contains results from cross-species comparison of differential
gene expression between Amaranthus palmeri and Amaranthus tuberculatus.

Files:
- common_up.csv
  Orthogroups containing genes up-regulated during imbibition in both species.

- common_down.csv
  Orthogroups containing genes down-regulated during imbibition in both species.

- common_housekeeping.csv
  Orthogroups containing constitutively expressed genes across conditions, representing candidate viability markers.

Description:
Differential expression results from each species were mapped to orthogroups.
Shared expression patterns were identified by selecting orthogroups with consistent direction of regulation and statistical significance across species.

These results were used to identify:
- candidate RNA markers of imbibition
- candidate RNA markers of viability

Notes:
- Genes shown represent one representative per orthogroup
  (selected by lowest adjusted p-value).
- Additional ranking metrics (e.g., CV, combined scores) were used for prioritization.