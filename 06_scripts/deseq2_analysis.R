###############################
# RNA-seq Differential Expression Analysis
# 
#
#
###############################

library(DESeq2)
library(tidyverse)
library(stringr)
library(tools)
library(apeglm)
library(Biostrings)
library(ggplotify)
library(ggpubr)

set.seed(123)

dir.create("../04_results/cross_species", recursive = TRUE, showWarnings = FALSE)
dir.create("../04_results/deseq2", recursive = TRUE, showWarnings = FALSE)
dir.create("../04_results/candidate_barcodes", recursive = TRUE, showWarnings = FALSE)

###############################
# 1. FUNCTION: run DESeq2 pipeline
###############################

run_deseq <- function(count_file, control_range) {
  
  counts <- read_delim(count_file, delim = "\t", comment = "#", col_types = cols())
  
  sample_cols <- colnames(counts)[7:ncol(counts)]
  
  clean_names <- basename(sample_cols) %>%
    file_path_sans_ext() %>%
    str_remove("\\.sorted$")
  
  colnames(counts)[7:ncol(counts)] <- clean_names
  
  sample_id <- str_extract(clean_names, "^S\\d+")
  num <- as.integer(str_remove(sample_id, "S"))
  
  condition <- ifelse(num %in% control_range, "Control", "Imbibed")
  condition <- factor(condition, levels = c("Control", "Imbibed"))
  
  coldata <- data.frame(row.names = clean_names,
                        sample = sample_id,
                        condition = condition)
  
  mat <- counts[, clean_names] %>% as.matrix()
  mat <- round(apply(mat, 2, as.numeric))
  storage.mode(mat) <- "integer"
  
  rownames(mat) <- counts$Geneid
  mat <- mat[rowSums(mat) > 0, ]
  
  dds <- DESeqDataSetFromMatrix(mat, coldata, design = ~ condition)
  dds <- collapseReplicates(dds, groupby = coldata$sample)
  dds <- DESeq(dds)
  
  res <- results(dds, contrast = c("condition", "Imbibed", "Control"))
  shrk <- lfcShrink(dds, coef = "condition_Imbibed_vs_Control", type = "apeglm")
  
  return(list(dds = dds, res = res, shrk = shrk))
}

###############################
# 2. Run analyses

# NOTE:
# Sample numbering differs between species in count files:
# - Palmeri: S1–S10
# - Tuberculatus: S11–S20
# Condition assignment is based on these numeric IDs:
# - First 5 samples = Control
# - Next 5 samples = Imbibed
###############################

pal <- run_deseq("../02_data/processed/palmeri_counts_ref.txt", 1:5)
tub <- run_deseq("../02_data/processed/tuberc_counts.txt", 11:15)

###############################
# 3. Convert to data frames
###############################

pal_df <- as.data.frame(pal$shrk) %>% rownames_to_column("gene")
tub_df <- as.data.frame(tub$shrk) %>% rownames_to_column("gene")

###############################
# 4. Orthogroup mapping
###############################

og_file <- "../03_orthology/Orthogroups.tsv"

# Read and clean orthogroups
og_raw <- read.delim(og_file, sep = "\t", check.names = FALSE, fill = TRUE)

# Remove empty columns
og_clean <- og_raw[, !is.na(colnames(og_raw)), drop = FALSE]

# Keep only columns that contain data
non_empty <- function(x) any(!is.na(x) & nzchar(trimws(as.character(x))))
species_cols <- setdiff(colnames(og_clean), "Orthogroup")
species_cols <- species_cols[sapply(og_clean[species_cols], non_empty)]

og <- og_clean[, c("Orthogroup", species_cols), drop = FALSE]

# ---------- Gene ID normalization functions ----------

strip_pal <- function(x) {
  x <- sub("[-_.]R[A-Za-z0-9]+$", "", x)
  x
}

strip_tub <- function(x) {
  x <- sub("-v[0-9.]+\\.a\\d+$", "", x)   # removes -v1.1.a1
  x <- sub("\\.a\\d+$", "", x)            # fallback
  x
}

# Convert to long format + normalize IDs
og_long <- og %>%
  pivot_longer(-Orthogroup, names_to = "species", values_to = "members") %>%
  mutate(members = coalesce(members, "")) %>%
  separate_rows(members, sep = ",\\s*") %>%
  mutate(members = trimws(members)) %>%
  filter(members != "") %>%
  mutate(
    gene_base = case_when(
      species == "palmeri.proteins" ~ strip_pal(members),
      species == "tuberculatus.proteins" ~ strip_tub(members),
      TRUE ~ members
    )
  ) %>%
  select(Orthogroup, species, gene_id = members, gene_base)

# Sanity check
unique(og_long$species)



###############################
# 5. Merge DE results with orthogroups
###############################

og_pal <- og_long %>% filter(species == "palmeri.proteins")
og_tub <- og_long %>% filter(species == "tuberculatus.proteins")

og_pal_join <- og_pal %>%
  left_join(pal_df, by = c("gene_base" = "gene"))

og_tub_join <- og_tub %>%
  left_join(tub_df, by = c("gene_base" = "gene"))

# ---------- Check join success ----------
cat("Join success (palmeri): ", mean(!is.na(og_pal_join$padj)), "\n")
cat("Join success (tuberculatus): ", mean(!is.na(og_tub_join$padj)), "\n")



###############################
# 6. Identify shared genes
###############################

# ---------- Helper filters ----------

get_up <- function(df) {
  df %>%
    filter(!is.na(padj),
           padj < 0.05,
           log2FoldChange >= 1)
}

get_down <- function(df) {
  df %>%
    filter(!is.na(padj),
           padj < 0.05,
           log2FoldChange <= -1)
}

get_hk <- function(df) {
  df %>%
    filter(!is.na(padj),
           padj > 0.5,
           abs(log2FoldChange) < 0.2,
           baseMean > 50)
}

# ---------- Select one representative per orthogroup ----------

pal_up <- og_pal_join %>%
  get_up() %>%
  group_by(Orthogroup) %>%
  slice_min(padj, n = 1, with_ties = FALSE) %>%
  ungroup()

tub_up <- og_tub_join %>%
  get_up() %>%
  group_by(Orthogroup) %>%
  slice_min(padj, n = 1, with_ties = FALSE) %>%
  ungroup()

pal_down <- og_pal_join %>%
  get_down() %>%
  group_by(Orthogroup) %>%
  slice_min(padj, n = 1, with_ties = FALSE) %>%
  ungroup()

tub_down <- og_tub_join %>%
  get_down() %>%
  group_by(Orthogroup) %>%
  slice_min(padj, n = 1, with_ties = FALSE) %>%
  ungroup()

pal_hk <- og_pal_join %>%
  get_hk() %>%
  group_by(Orthogroup) %>%
  slice_max(baseMean, n = 1, with_ties = FALSE) %>%
  ungroup()

tub_hk <- og_tub_join %>%
  get_hk() %>%
  group_by(Orthogroup) %>%
  slice_max(baseMean, n = 1, with_ties = FALSE) %>%
  ungroup()


# ---------- Identify shared orthogroups ----------

common_up_ogs   <- intersect(pal_up$Orthogroup,   tub_up$Orthogroup)
common_down_ogs <- intersect(pal_down$Orthogroup, tub_down$Orthogroup)
common_hk_ogs   <- intersect(pal_hk$Orthogroup,   tub_hk$Orthogroup)


# ---------- Build final tables ----------

common_up <- pal_up %>%
  filter(Orthogroup %in% common_up_ogs) %>%
  select(Orthogroup,
         pal_gene = gene_base,
         pal_LFC = log2FoldChange,
         pal_padj = padj) %>%
  inner_join(
    tub_up %>%
      filter(Orthogroup %in% common_up_ogs) %>%
      select(Orthogroup,
             tub_gene = gene_base,
             tub_LFC = log2FoldChange,
             tub_padj = padj),
    by = "Orthogroup"
  ) %>%
  filter(sign(pal_LFC) == sign(tub_LFC))


common_down <- pal_down %>%
  filter(Orthogroup %in% common_down_ogs) %>%
  select(Orthogroup,
         pal_gene = gene_base,
         pal_LFC = log2FoldChange,
         pal_padj = padj) %>%
  inner_join(
    tub_down %>%
      filter(Orthogroup %in% common_down_ogs) %>%
      select(Orthogroup,
             tub_gene = gene_base,
             tub_LFC = log2FoldChange,
             tub_padj = padj),
    by = "Orthogroup"
  ) %>%
  filter(sign(pal_LFC) == sign(tub_LFC))


common_housekeeping <- pal_hk %>%
  filter(Orthogroup %in% common_hk_ogs) %>%
  select(Orthogroup,
         pal_gene = gene_base,
         pal_LFC = log2FoldChange,
         pal_padj = padj,
         pal_baseMean = baseMean) %>%
  inner_join(
    tub_hk %>%
      filter(Orthogroup %in% common_hk_ogs) %>%
      select(Orthogroup,
             tub_gene = gene_base,
             tub_LFC = log2FoldChange,
             tub_padj = padj,
             tub_baseMean = baseMean),
    by = "Orthogroup"
  )




###############################
# 7. Export results
###############################

write.csv(common_up,
          file = "../04_results/cross_species/common_up.csv",
          row.names = FALSE)

write.csv(common_down,
          file = "../04_results/cross_species/common_down.csv",
          row.names = FALSE)

write.csv(common_housekeeping,
          file = "../04_results/cross_species/common_housekeeping.csv",
          row.names = FALSE)


write.csv(pal_df,
          file = "../04_results/deseq2/palmeri_shrunken_results.csv",
          row.names = FALSE)

write.csv(tub_df,
          file = "../04_results/deseq2/tuberculatus_shrunken_results.csv",
          row.names = FALSE)


###############################
# 8. Create MA plots
###############################

# Palmeri MA plot
plotMA(pal$shrk, ylim = c(-5, 5))

# Tuberculatus MA plot
plotMA(tub$shrk, ylim = c(-5, 5))

p_ma_pal <- as.ggplot(function() {
  par(
    bg = "white",
    mar = c(6, 5, 2, 2),   # big margins (this fixes label clipping)
    xaxs = "i", yaxs = "i"
  )
  plotMA(pal$shrk, ylim = c(-5, 5))
}) +
  theme(
    panel.background = element_rect(fill = "white"),
    plot.background = element_rect(fill = "white"),
    panel.grid = element_blank()
  )


p_ma_tub <- as.ggplot(function() {
  par(
    bg = "white",
    mar = c(6, 5, 2, 2),  
    xaxs = "i", yaxs = "i"
  )
  plotMA(tub$shrk, ylim = c(-5, 5))
}) +
  theme(
    panel.background = element_rect(fill = "white"),
    plot.background = element_rect(fill = "white"),
    panel.grid = element_blank()
  )


###############################
# 9. PCA
###############################

# ---------- Palmeri PCA ----------

pal_vsd <- vst(pal$dds, blind = FALSE)

pal_pca <- plotPCA(pal_vsd, intgroup = "condition", returnData = TRUE)

percentVar_pal <- round(100 * attr(pal_pca, "percentVar"))

# Palmeri PCA
p_pca_pal <- ggplot(pal_pca, aes(PC1, PC2, color = condition)) +
  geom_point(size = 3) +
  xlab(paste0("PC1: ", percentVar_pal[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar_pal[2], "% variance")) +
  theme_classic() +
  theme(
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    plot.margin = margin(10, 10, 10, 10)
  )



# ---------- Tuberculatus PCA ----------

tub_vsd <- vst(tub$dds, blind = FALSE)

tub_pca <- plotPCA(tub_vsd, intgroup = "condition", returnData = TRUE)

percentVar_tub <- round(100 * attr(tub_pca, "percentVar"))

# Tuberculatus PCA
p_pca_tub <- ggplot(tub_pca, aes(PC1, PC2, color = condition)) +
  geom_point(size = 3) +
  xlab(paste0("PC1: ", percentVar_tub[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar_tub[2], "% variance")) +
  theme_classic() +
  theme(
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    plot.margin = margin(10, 10, 10, 10)
  )


### Creating and exporting manuscript figure 1 ###

panel_plot <- ggarrange(
  p_ma_pal, p_pca_pal,
  p_ma_tub, p_pca_tub,
  ncol = 2, nrow = 2,
  labels = c("A", "B", "C", "D"),
  font.label = list(size = 14, face = "bold"),
  common.legend = TRUE,
  legend = "bottom", 
  align = "hv"
)

ggsave(
  "../05_figures/Figure1_MA_PCA_panel.png",
  plot = panel_plot,
  width = 11,
  height = 9, 
  dpi = 300,
  bg = "white"
)

###############################
# 10. Barcode Candidate Pool
###############################

# Add source type
common_up <- common_up %>% mutate(type = "up")
common_down <- common_down %>% mutate(type = "down")
common_housekeeping <- common_housekeeping %>% mutate(type = "housekeeping")

# Combine into one pool
barcode_pool <- bind_rows(
  common_up,
  common_down,
  common_housekeeping
)


# Load sequences

pal_seqs <- readAAStringSet("../02_data/reference/palmeri.proteins.faa")
tub_seqs <- readAAStringSet("../02_data/reference/tuberculatus.proteins.faa")

# Clean palmeri IDs
names(pal_seqs) <- sub("-R[A-Z]$", "", names(pal_seqs))

# Clean tuberculatus IDs
names(tub_seqs) <- sub("-v[0-9.]+\\.a\\d+$", "", names(tub_seqs))


# Extract sequences for barcode candidates
pal_subset <- pal_seqs[names(pal_seqs) %in% barcode_pool$pal_gene]
tub_subset <- tub_seqs[names(tub_seqs) %in% barcode_pool$tub_gene]


#Pairwise comparison

compare_pair <- function(pal_gene, tub_gene) {
  
  if (!(pal_gene %in% names(pal_seqs)) || !(tub_gene %in% names(tub_seqs))) {
    return(NA)
  }
  
  pal <- as.character(pal_seqs[[pal_gene]])
  tub <- as.character(tub_seqs[[tub_gene]])
  
  # Truncate to shorter sequence (simple, robust)
  min_len <- min(nchar(pal), nchar(tub))
  
  if (min_len == 0) return(NA)
  
  pal_sub <- substr(pal, 1, min_len)
  tub_sub <- substr(tub, 1, min_len)
  
  # Compute identity
  matches <- sum(strsplit(pal_sub, "")[[1]] == strsplit(tub_sub, "")[[1]])
  percent_identity <- (matches / min_len) * 100
  
  return(percent_identity)
}



# Apply to barcode pool - lower identity = more divergent, higher identity = more similar
barcode_pool$percent_identity <- mapply(
  compare_pair,
  barcode_pool$pal_gene,
  barcode_pool$tub_gene
)


barcode_pool$pal_length <- sapply(
  barcode_pool$pal_gene,
  function(g) if (g %in% names(pal_seqs)) nchar(as.character(pal_seqs[[g]])) else NA
)

barcode_pool$tub_length <- sapply(
  barcode_pool$tub_gene,
  function(g) if (g %in% names(tub_seqs)) nchar(as.character(tub_seqs[[g]])) else NA
)

barcode_pool$length_ratio <- barcode_pool$pal_length / barcode_pool$tub_length


barcode_pool <- barcode_pool %>%
  mutate(length_flag = ifelse(length_ratio < 0.5 | length_ratio > 2,
                              "check",
                              "ok"))


# Export
write.csv(
  barcode_pool,
  file = "../04_results/candidate_barcodes/barcode_candidate_pool.csv",
  row.names = FALSE
)


###############################
# 11. Generating Table 1
###############################

# ---------- Rank upregulated genes ----------

top_up <- common_up %>%
  mutate(
    mean_LFC = (pal_LFC + tub_LFC) / 2
  ) %>%
  arrange(desc(mean_LFC)) %>%
  slice_head(n = 5) %>%
  mutate(category = "Upregulated")

# ---------- Rank downregulated genes ----------
top_down <- common_down %>%
  mutate(
    mean_LFC = (pal_LFC + tub_LFC) / 2
  ) %>%
  arrange(mean_LFC) %>%   # most negative first
  slice_head(n = 5) %>%
  mutate(category = "Downregulated")

# ---------- Rank housekeeping genes ----------
top_hk <- common_housekeeping %>%
  mutate(
    mean_expression = (pal_baseMean + tub_baseMean) / 2
  ) %>%
  arrange(desc(mean_expression)) %>%
  slice_head(n = 3) %>%
  mutate(category = "Housekeeping")



# ---------- Add percent identity info ----------
top_up <- top_up %>%
  left_join(
    barcode_pool %>% select(Orthogroup, percent_identity),
    by = "Orthogroup"
  )

top_down <- top_down %>%
  left_join(
    barcode_pool %>% select(Orthogroup, percent_identity),
    by = "Orthogroup"
  )

top_hk <- top_hk %>%
  left_join(
    barcode_pool %>% select(Orthogroup, percent_identity),
    by = "Orthogroup"
  )

# ---------- Build and export table ----------

final_table <- bind_rows(
  top_up,
  top_down,
  top_hk
)

final_table_clean <- final_table %>%
  select(
    category,
    Orthogroup,
    pal_gene, pal_LFC, pal_padj,
    tub_gene, tub_LFC, tub_padj,
    percent_identity
  ) %>%
  mutate(
    pal_padj = formatC(pal_padj, format = "e", digits = 2),
    tub_padj = formatC(tub_padj, format = "e", digits = 2),
    percent_identity = round(percent_identity, 1)
  )

write.csv(
  final_table_clean,
  "../04_results/cross_species/Table1_final_candidates.csv",
  row.names = FALSE
)

###############################
# 12. Export Supplementary Gene Lists
###############################

# ---------- Attach baseMean back to datasets ----------

# Attach baseMean WITHOUT overwriting originals
common_up_expr <- common_up %>%
  left_join(
    pal_df %>% select(gene, baseMean),
    by = c("pal_gene" = "gene")
  ) %>%
  rename(pal_baseMean = baseMean) %>%
  left_join(
    tub_df %>% select(gene, baseMean),
    by = c("tub_gene" = "gene")
  ) %>%
  rename(tub_baseMean = baseMean)


common_down_expr <- common_down %>%
  left_join(
    pal_df %>% select(gene, baseMean),
    by = c("pal_gene" = "gene")
  ) %>%
  rename(pal_baseMean = baseMean) %>%
  left_join(
    tub_df %>% select(gene, baseMean),
    by = c("tub_gene" = "gene")
  ) %>%
  rename(tub_baseMean = baseMean)



# ---------- Rank UPREGULATED genes ----------

common_up_full <- common_up_expr %>%
  mutate(
    mean_LFC = (pal_LFC + tub_LFC) / 2,
    mean_expression = (pal_baseMean + tub_baseMean) / 2,
    category = "Upregulated"
  ) %>%
  arrange(desc(mean_LFC))



# ---------- Rank DOWNREGULATED genes ----------

common_down_full <- common_down_expr %>%
  mutate(
    mean_LFC = (pal_LFC + tub_LFC) / 2,
    mean_expression = (pal_baseMean + tub_baseMean) / 2,
    category = "Downregulated"
  ) %>%
  arrange(mean_LFC)



# ---------- Rank HOUSEKEEPING genes ----------

common_hk_full <- common_housekeeping %>%
  mutate(
    mean_LFC = (pal_LFC + tub_LFC) / 2,
    mean_expression = (pal_baseMean + tub_baseMean) / 2,
    category = "Housekeeping"
  ) %>%
  arrange(desc(mean_expression))


# ---------- Combine all ----------

supplementary_table <- bind_rows(
  common_up_full,
  common_down_full,
  common_hk_full
)


# ---------- Add rank within category (very useful) ----------

supplementary_table <- supplementary_table %>%
  group_by(category) %>%
  mutate(rank_within_category = row_number()) %>%
  ungroup()


# ---------- Final column order ----------

supplementary_table <- supplementary_table %>%
  select(
    category,
    rank_within_category,
    Orthogroup,
    pal_gene,
    pal_LFC,
    pal_padj,
    pal_baseMean,
    tub_gene,
    tub_LFC,
    tub_padj,
    tub_baseMean,
    mean_LFC,
    mean_expression
  )


# ---------- Export ----------

write.csv(
  supplementary_table,
  "../04_results/cross_species/Supplementary_Table_S1_full_gene_lists.csv",
  row.names = FALSE
)

#---------- Functional annotation for 13 select genes ----------
genes <- c(
  "At.02g078060",
  "At.02g070440",
  "At.02g153600",
  "At.01g023160",
  "At.04g185870",
  "At.01g060550",
  "At.03g173890",
  "At.04g183620",
  "At.06g228130",
  "At.03g173880",
  "At.05g199510",
  "At.01g062020",
  "At.05g213500"
)

seq_subset <- tub_seqs[names(tub_seqs) %in% genes]

# Export to fasta
writeXStringSet(
  seq_subset,
  filepath = "../04_results/cross_species/top_genes_for_blast.fasta"
)
