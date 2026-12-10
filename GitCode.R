# =============================================================================
# MICROBIOME ANALYSIS WORKFLOW - HIV/TB Cohort Study
# =============================================================================
# Author: Artur Trancoso lopo de Queiroz and Tiago Feitosa Mota
# Description: Complete analysis pipeline for 16S rRNA microbiome data
#              including quality control, diversity, differential abundance,
#              and integration with immunological markers.
#              This script expects data files in the 'data/' folder and
#              outputs results in the 'results/' folder.
# =============================================================================

# =============================================================================
# 0. SETUP: Directory paths and options
# =============================================================================

# Set working directory to project root (adjust if needed)
# setwd("/path/to/project")

# Define input/output directories
data_dir   <- "data"
results_dir <- "results"

# Create results folder if it doesn't exist
if (!dir.exists(results_dir)) dir.create(results_dir, recursive = TRUE)

# =============================================================================
# 1. PACKAGE LOADING
# =============================================================================

# Data import and manipulation
library(qiime2R)      # v0.99.6 - QIIME2 data import
library(phyloseq)     # v1.54.0 - Microbiome data analysis
library(dplyr)        # v1.1.4 - Data manipulation
library(tibble)       # v3.3.0 - Modern data frames
library(tidyr)        # v1.3.0 - Data tidying

# Compositional analysis
#source("scripts/Inhouse_functions.R")  # if you have custom functions
library(ComplexHeatmap)   # v2.26.0 - Heatmaps
library(microbiome)       # v1.32.0 - Microbiome utilities

# Alpha diversity
library(ape)          # v5.8.1 - Phylogenetics
library(picante)      # v1.8.2 - Phylogenetic diversity
library(iNEXT)        # v3.0.2 - Rarefaction curves

# Beta diversity
library(vegan)        # v2.7.2 - Community ecology
library(philr)        # v1.36.0 - PhILR transformation

# Differential abundance
library(DESeq2)       # v1.50.2 - Differential expression
library(glmGamPoi)    # v1.12.0 - Efficient GLM fitting

# Functional analysis (optional)
# library(MicrobiomeProfiler)  # v1.16.0
# library(clusterProfiler)     # v4.18.2
# library(enrichplot)          # v1.30.3
# libraty(MicrobiomeStat).     # v1.4.1

# Visualization
library(ggplot2)      # v4.0.0 - Plotting
library(ggpubr)       # v0.6.2 - Publication-ready plots
library(ggrepel)      # v0.9.5 - Label repulsion
library(cowplot)      # v1.1.3 - Plot arrangement
library(easyGgplot2)  # v1.0.0 - Multi-plot helper

# Contamination detection
library(decontam)     # v1.20.0 - Contaminant identification
library(microViz)     # v0.12.0 - Microbiome visualization helpers

# Reporting
library(openxlsx)     # v4.2.5.2 - Excel export
library(arsenal)      # v3.6.3 - Summary tables

# Additional statistical tests
library(rstatix)      # v0.7.2 - Effect sizes and Dunn's test
library(PMCMRplus)    # v1.9.10 - Jonckheere-Terpstra test

# =============================================================================
# 2. DATA IMPORT
# =============================================================================

# Define file paths (all files should be in the 'data' folder)
path_features <- file.path(data_dir, "table.qza")
path_taxonomy <- file.path(data_dir, "taxonomy_silvaV3V4_99.qza")
path_metadata <- file.path(data_dir, "mapping.txt")
path_tree     <- file.path(data_dir, "fasttree-tree.qza")
path_clinical <- file.path(data_dir, "Clinical_metadata.txt")
path_early    <- file.path(data_dir, "EarlyMetadata.txt")

# Import QIIME2 artifacts as phyloseq object
physeq_raw <- qza_to_phyloseq(
  features = path_features,
  taxonomy = path_taxonomy,
  metadata = path_metadata,
  tree = path_tree
)

# =============================================================================
# 3. METADATA INTEGRATION
# =============================================================================

# Load clinical metadata
clinical_data <- read.table(path_clinical, header = TRUE, sep = "\t") %>%
  dplyr::filter(studyid %in% rownames(physeq_raw@sam_data))

# Load early death outcomes
early_death_data <- read.csv(path_early, header = TRUE, sep = "\t") %>%
  dplyr::filter(SampleID %in% clinical_data$studyid)

# Merge metadata
clinical_data$earlydeaths <- early_death_data$earlydeaths

# Update phyloseq sample data
physeq_raw@sam_data$studyid <- rownames(physeq_raw@sam_data)
physeq_raw <- subset_samples(physeq_raw, studyid %in% clinical_data$studyid)

merged_sample_data <- sample_data(
  merge(
    as.data.frame(as.matrix(physeq_raw@sam_data)),
    clinical_data
  )
)
rownames(merged_sample_data) <- clinical_data$studyid
sample_data(physeq_raw) <- merged_sample_data

# =============================================================================
# 4. INITIAL PROCESSING AND ASV LABELING
# =============================================================================

# Add ASV identifiers to taxonomy table
taxonomy_df <- as.data.frame(physeq_raw@tax_table)
otu_counts <- as.data.frame(abundances(physeq_raw))
taxonomy_df$ASV <- rownames(otu_counts)

# Update taxonomy table with ASV IDs
taxonomy_matrix <- as.matrix(taxonomy_df)
tax_table(physeq_raw) <- tax_table(taxonomy_matrix)

# Remove zero-count taxa and samples
physeq_clean <- prune_taxa(taxa_sums(physeq_raw) >= 1, physeq_raw)
physeq_clean <- prune_samples(sample_sums(physeq_clean) >= 1, physeq_clean)

# Remove unclassified "Incertae_Sedis" taxa
physeq_clean <- subset_taxa(
  physeq_clean,
  !ASV %in% taxa_names(subset_taxa(physeq_clean, Genus == "Incertae_Sedis"))
)

# =============================================================================
# 5. CONTAMINATION REMOVAL (decontam)
# =============================================================================

# Identify low-biomass samples as proxy controls
low_biomass_threshold <- 1000
sample_data(physeq_clean)$is_negative_control <- 
  ifelse(sample_sums(physeq_clean) < low_biomass_threshold, TRUE, FALSE)

message(
  "Samples classified as proxy negatives: ",
  sum(sample_data(physeq_clean)$is_negative_control)
)

# Apply prevalence-based contamination detection
contaminant_results <- isContaminant(
  physeq_clean,
  method = "prevalence",
  neg = "is_negative_control",
  threshold = 0.5,
  normalize = TRUE
)

# Add contamination status to taxonomy table
tax_table(physeq_clean) <- cbind(
  tax_table(physeq_clean),
  contaminant = contaminant_results$contaminant
)

# Remove contaminant ASVs
physeq_decontam <- prune_taxa(!contaminant_results$contaminant, physeq_clean)

# Re-prune zero-count features
physeq_decontam <- prune_taxa(taxa_sums(physeq_decontam) >= 1, physeq_decontam)
physeq_decontam <- prune_samples(sample_sums(physeq_decontam) >= 1, physeq_decontam)

# Apply additional prevalence filter (≥ 20 reads in ≥ 15% of samples)
physeq_filtered <- physeq_decontam %>%
  tax_filter(min_prevalence = 0.15) %>%
  prune_taxa(taxa_sums(.) >= 20, .)

message("ASVs after contamination filtering: ", ntaxa(physeq_filtered))
message("Samples after contamination filtering: ", nsamples(physeq_filtered))

# =============================================================================
# 6. SUPPLEMENTARY TABLE: CONTAMINANT PROFILE
# =============================================================================

suspect_genera <- c(
  "Cutibacterium", "Pseudomonas", "Acinetobacter",
  "Flavobacterium", "Comamonas", "Variovorax"
)

# Extract data for suspect genera
otu_matrix <- as.data.frame(otu_table(physeq_filtered))
taxonomy_df <- as.data.frame(tax_table(physeq_filtered))
taxonomy_df$ASV <- rownames(taxonomy_df)

metadata_df <- as.data.frame(sample_data(physeq_filtered))
metadata_df$Sample <- rownames(metadata_df)
metadata_df$Total_Reads <- colSums(otu_matrix)[metadata_df$Sample]

# Identify suspect ASVs
suspect_asvs <- taxonomy_df %>%
  filter(Genus %in% suspect_genera) %>%
  pull(ASV)

if (length(suspect_asvs) > 0) {
  message("Found ", length(suspect_asvs), " ASVs in suspect genera")
  
  # Extract suspect counts
  otu_suspect <- otu_matrix[rownames(otu_matrix) %in% suspect_asvs, , drop = FALSE]
  otu_suspect$ASV <- rownames(otu_suspect)
  
  # Transform to long format
  suspect_long <- otu_suspect %>%
    pivot_longer(cols = -ASV, names_to = "Sample", values_to = "Count") %>%
    left_join(taxonomy_df %>% select(ASV, Genus), by = "ASV") %>%
    group_by(Sample, Genus) %>%
    summarise(Genus_Count = sum(Count), .groups = "drop") %>%
    left_join(metadata_df, by = "Sample")
  
  # Summarize by treatment group
  group_total_reads <- metadata_df %>%
    group_by(Treatment) %>%
    summarise(Group_Total_Reads = sum(Total_Reads), .groups = "drop")
  
  suspect_summary <- suspect_long %>%
    group_by(Treatment, Genus) %>%
    summarise(
      N_Samples_Present = sum(Genus_Count > 0),
      Median_Reads_Per_Sample = median(Genus_Count),
      Total_Reads_Genus = sum(Genus_Count),
      Prevalence_Percent = mean(Genus_Count > 0) * 100,
      .groups = "drop"
    ) %>%
    left_join(group_total_reads, by = "Treatment") %>%
    mutate(
      Proportion_Of_Group_Reads = Total_Reads_Genus / Group_Total_Reads
    ) %>%
    select(
      Treatment, Genus, N_Samples_Present, Median_Reads_Per_Sample,
      Total_Reads_Genus, Proportion_Of_Group_Reads, Prevalence_Percent
    ) %>%
    arrange(Treatment, desc(Proportion_Of_Group_Reads))
  
  # Read depth summary
  read_depth_summary <- metadata_df %>%
    group_by(Treatment) %>%
    summarise(
      Median_Read_Depth = median(Total_Reads),
      Min_Read_Depth = min(Total_Reads),
      Max_Read_Depth = max(Total_Reads),
      .groups = "drop"
    )
  
  # Export to Excel
  wb <- createWorkbook()
  addWorksheet(wb, "Suspect_Genera_Profile")
  writeData(wb, "Suspect_Genera_Profile", suspect_summary)
  addWorksheet(wb, "Read_Depth_by_Group")
  writeData(wb, "Read_Depth_by_Group", read_depth_summary)
  
  saveWorkbook(
    wb,
    file.path(results_dir, "Supplementary_Table_Contaminant_Profile.xlsx"),
    overwrite = TRUE
  )
}

# =============================================================================
# 7. PREPARE COVARIATES FOR DESeq2 MODELS
# =============================================================================

physeq_model <- physeq_filtered

# Log-transform viral load (replace NAs with 0)
physeq_model@sam_data$HIV_ViralLoadLog <- 
  as.numeric(physeq_model@sam_data$HIV_ViralLoadLog)
physeq_model@sam_data$HIV_ViralLoadLog[
  is.na(physeq_model@sam_data$HIV_ViralLoadLog)
] <- 0

# Log2-transform CD4 (replace NAs with 0)
physeq_model@sam_data$CD4 <- log2(physeq_model@sam_data$CD4 + 1)
physeq_model@sam_data$CD4[is.na(physeq_model@sam_data$CD4)] <- 0

# Replace missing ART status with "NI" (Not Initiated)
physeq_model@sam_data$ARTstatus[
  is.na(physeq_model@sam_data$ARTstatus)
] <- "NI"
physeq_model@sam_data$ARTstatus <- as.factor(physeq_model@sam_data$ARTstatus)

# Log2-transform age (replace NAs with 0)
physeq_model@sam_data$age <- log2(physeq_model@sam_data$age + 1)
physeq_model@sam_data$age[is.na(physeq_model@sam_data$age)] <- 0

# =============================================================================
# 8. DESeq2 DIFFERENTIAL ABUNDANCE ANALYSIS
# =============================================================================

# Helper function to run DESeq2 with full covariate model
run_deseq2 <- function(physeq_obj, ref_level, test_level, covariates = NULL) {
  
  if (is.null(covariates)) {
    formula <- as.formula("~ Treatment")
  } else {
    formula <- as.formula(
      paste("~", paste(c("Treatment", covariates), collapse = " + "))
    )
  }
  
  dds <- phyloseq_to_deseq2(physeq_obj, formula)
  dds <- DESeq(dds, test = "Wald", fitType = "glmGamPoi")
  
  res <- results(dds, cooksCutoff = FALSE, 
                 contrast = c("Treatment", test_level, ref_level),
                 pAdjustMethod = "BH")
  
  res <- lfcShrink(dds, contrast = c("Treatment", test_level, ref_level),
                   res = res, type = "ashr")
  return(res)
}

# Define covariates for all models
covariates <- c("HIV_ViralLoadLog", "ARTstatus", "CD4", "age", "Sex")

# ---- 8.1 Dead vs Survivor ----
physeq_dead_vs_survivor <- subset_samples(physeq_model, Treatment != "HIV")
res_dead_vs_survivor <- run_deseq2(
  physeq_dead_vs_survivor,
  ref_level = "Survivor",
  test_level = "Dead",
  covariates = covariates
)

sig_dead_vs_survivor <- res_dead_vs_survivor[
  which(res_dead_vs_survivor$padj < 0.05 & abs(res_dead_vs_survivor$log2FoldChange) > 1),
]
sig_dead_vs_survivor <- cbind(
  as(sig_dead_vs_survivor, "data.frame"),
  as(tax_table(physeq_dead_vs_survivor)[rownames(sig_dead_vs_survivor), ], "matrix")
)
sig_dead_vs_survivor$Comp <- "Dead_vs_Survivor"

# ---- 8.2 Survivor vs HIV ----
physeq_survivor_vs_hiv <- subset_samples(physeq_model, Treatment != "Dead")
res_survivor_vs_hiv <- run_deseq2(
  physeq_survivor_vs_hiv,
  ref_level = "HIV",
  test_level = "Survivor",
  covariates = covariates[-2]  # exclude ARTstatus if needed
)

sig_survivor_vs_hiv <- res_survivor_vs_hiv[
  which(res_survivor_vs_hiv$padj < 0.05 & abs(res_survivor_vs_hiv$log2FoldChange) > 1.4),
]
sig_survivor_vs_hiv <- cbind(
  as(sig_survivor_vs_hiv, "data.frame"),
  as(tax_table(physeq_survivor_vs_hiv)[rownames(sig_survivor_vs_hiv), ], "matrix")
)
sig_survivor_vs_hiv$Comp <- "Survivor_vs_HIV"

# ---- 8.3 Dead vs HIV ----
physeq_dead_vs_hiv <- subset_samples(physeq_model, Treatment != "Survivor")
res_dead_vs_hiv <- run_deseq2(
  physeq_dead_vs_hiv,
  ref_level = "HIV",
  test_level = "Dead",
  covariates = covariates
)

sig_dead_vs_hiv <- res_dead_vs_hiv[
  which(res_dead_vs_hiv$padj < 0.05 & abs(res_dead_vs_hiv$log2FoldChange) > 1),
]
sig_dead_vs_hiv <- cbind(
  as(sig_dead_vs_hiv, "data.frame"),
  as(tax_table(physeq_dead_vs_hiv)[rownames(sig_dead_vs_hiv), ], "matrix")
)
sig_dead_vs_hiv$Comp <- "Death_vs_HIV"

# ---- 8.4 Early/Late Death vs Survivor (using 'earlydeaths') ----
dds_early <- phyloseq_to_deseq2(
  physeq_model,
  ~ earlydeaths + HIV_ViralLoadLog + ARTstatus + CD4 + age + Sex
)
dds_early <- DESeq(dds_early, test = "Wald", fitType = "glmGamPoi")

res_early_vs_survivor <- results(
  dds_early,
  cooksCutoff = FALSE,
  contrast = c("earlydeaths", "early.death", "Survived")
)
res_early_vs_survivor <- lfcShrink(
  dds_early,
  contrast = c("earlydeaths", "early.death", "Survived"),
  res = res_early_vs_survivor,
  type = "ashr"
)

sig_early_vs_survivor <- res_early_vs_survivor[
  which(res_early_vs_survivor$padj < 0.05 & abs(res_early_vs_survivor$log2FoldChange) > 1),
]
sig_early_vs_survivor <- cbind(
  as(sig_early_vs_survivor, "data.frame"),
  as(tax_table(physeq_model)[rownames(sig_early_vs_survivor), ], "matrix")
)
sig_early_vs_survivor$Comp <- "Early_death_vs_Survivor"

res_late_vs_survivor <- results(
  dds_early,
  cooksCutoff = FALSE,
  contrast = c("earlydeaths", "Dead", "Survived")
)
res_late_vs_survivor <- lfcShrink(
  dds_early,
  contrast = c("earlydeaths", "Dead", "Survived"),
  res = res_late_vs_survivor,
  type = "ashr"
)

sig_late_vs_survivor <- res_late_vs_survivor[
  which(res_late_vs_survivor$padj < 0.05 & abs(res_late_vs_survivor$log2FoldChange) > 1.4),
]
sig_late_vs_survivor <- cbind(
  as(sig_late_vs_survivor, "data.frame"),
  as(tax_table(physeq_model)[rownames(sig_late_vs_survivor), ], "matrix")
)
sig_late_vs_survivor$Comp <- "late_death_vs_Survivor"

# =============================================================================
# 9. FIGURE 5: DIFFERENTIAL ABUNDANCE PLOTS
# =============================================================================

fig5_data <- rbind(
  sig_dead_vs_survivor[sig_dead_vs_survivor$baseMean > 10, ],
  sig_early_vs_survivor[sig_early_vs_survivor$baseMean > 10, ],
  sig_late_vs_survivor[sig_late_vs_survivor$baseMean > 10, ]
)

figure5 <- ggplot(fig5_data[complete.cases(fig5_data$Genus),], 
                  aes(x = Genus, y = log2FoldChange)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.5, colour = "grey50") +
  geom_col(fill = "#CC79A7") +
  coord_flip() +
  facet_wrap(
    ~ Comp,
    scales = "free_x",
    labeller = labeller(
      Comp = c(
        "Dead_vs_Survivor" = "A",
        "Early_death_vs_Survivor" = "B",
        "late_death_vs_Survivor" = "C"
      )
    )
  ) +
  theme_bw() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", hjust = 0),
    strip.placement = "outside"
  ) +
  labs(x = "", y = "log2 Fold Change")

# Export figure 5
ggsave(file.path(results_dir, "Figure5_Differential_Abundance_Death.pdf"),
       plot = figure5, width = 10, height = 6)

# =============================================================================
# 10. SENSITIVITY ANALYSIS (EXCLUDE LOW-READ SAMPLES - BOTTOM 10%)
# =============================================================================

# Function to run DESeq2 flexibly (for different grouping variables)
run_deseq2_flex <- function(physeq_obj, group_var, ref_level, test_level, covariates) {
  formula <- as.formula(
    paste("~", paste(c(group_var, covariates), collapse = " + "))
  )
  dds <- phyloseq_to_deseq2(physeq_obj, formula)
  dds <- DESeq(dds, test = "Wald", fitType = "glmGamPoi")
  res <- results(dds, cooksCutoff = FALSE, 
                 contrast = c(group_var, test_level, ref_level))
  res <- lfcShrink(dds, contrast = c(group_var, test_level, ref_level),
                   res = res, type = "ashr")
  return(res)
}

# Function to compare original vs filtered results
compare_results <- function(res_orig, res_filt) {
  df_orig <- as.data.frame(res_orig) %>% mutate(ASV = rownames(.))
  df_filt <- as.data.frame(res_filt) %>% mutate(ASV = rownames(.))
  
  comparison_df <- inner_join(df_orig, df_filt, by = "ASV", suffix = c("_orig", "_filt"))
  
  comparison_df$significant_orig <- ifelse(
    !is.na(comparison_df$padj_orig) &
      comparison_df$padj_orig < 0.05 &
      abs(comparison_df$log2FoldChange_orig) > 1.4,
    "Significant", "Not significant"
  )
  return(comparison_df)
}

# Identify bottom 10% samples
read_counts <- sample_sums(physeq_model)
low_read_threshold <- quantile(read_counts, probs = 0.1, na.rm = TRUE)
low_read_samples <- names(read_counts[read_counts <= low_read_threshold])

message("10th percentile threshold: ", round(low_read_threshold), " reads")
message("Excluding ", length(low_read_samples), " samples")

physeq_high_reads <- prune_samples(
  !(sample_names(physeq_model) %in% low_read_samples),
  physeq_model
)
physeq_high_reads <- prune_taxa(taxa_sums(physeq_high_reads) > 0, physeq_high_reads)

# Run sensitivity for each comparison
sensitivity_results <- list()

# Dead vs Survivor
physeq_dead_vs_surv <- subset_samples(physeq_model, Treatment != "HIV")
res_orig_dead <- run_deseq2_flex(physeq_dead_vs_surv, "Treatment", "Survivor", "Dead", covariates)
res_filt_dead <- run_deseq2_flex(physeq_high_reads %>% subset_samples(Treatment != "HIV"), 
                                 "Treatment", "Survivor", "Dead", covariates)
sensitivity_results[["Dead_vs_Survivor"]] <- compare_results(res_orig_dead, res_filt_dead)

# Early and Late death (using 'earlydeaths')
physeq_tbhiv <- subset_samples(physeq_model, Treatment != "HIV")
res_orig_early <- run_deseq2_flex(physeq_tbhiv, "earlydeaths", "Survived", "early.death", covariates)
res_filt_early <- run_deseq2_flex(physeq_high_reads %>% subset_samples(Treatment != "HIV"),
                                  "earlydeaths", "Survived", "early.death", covariates)
sensitivity_results[["Early_Death_vs_Survivor"]] <- compare_results(res_orig_early, res_filt_early)

res_orig_late <- run_deseq2_flex(physeq_tbhiv, "earlydeaths", "Survived", "Dead", covariates)
res_filt_late <- run_deseq2_flex(physeq_high_reads %>% subset_samples(Treatment != "HIV"),
                                 "earlydeaths", "Survived", "Dead", covariates)
sensitivity_results[["Late_Death_vs_Survivor"]] <- compare_results(res_orig_late, res_filt_late)

# Combine and plot
combined_df <- bind_rows(
  sensitivity_results[["Dead_vs_Survivor"]] %>% mutate(Comparison = "Dead vs Survivor"),
  sensitivity_results[["Early_Death_vs_Survivor"]] %>% mutate(Comparison = "Early Death vs Survivor"),
  sensitivity_results[["Late_Death_vs_Survivor"]] %>% mutate(Comparison = "Late Death vs Survivor")
)

cor_summary <- combined_df %>%
  group_by(Comparison) %>%
  summarise(
    cor_coef = cor(log2FoldChange_orig, log2FoldChange_filt, 
                   method = "spearman", use = "complete.obs"),
    .groups = "drop"
  ) %>%
  mutate(label = paste0("ρ = ", round(cor_coef, 3)))

sensitivity_plot <- ggplot(
  combined_df,
  aes(x = log2FoldChange_orig, y = log2FoldChange_filt, color = significant_orig)
) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "darkgray", linewidth = 0.8) +
  geom_point(alpha = 0.7, size = 2.5) +
  scale_color_manual(values = c("Not significant" = "gray70", "Significant" = "red3")) +
  facet_wrap(~ Comparison) +
  geom_text(
    data = cor_summary,
    aes(x = -Inf, y = Inf, label = label),
    hjust = -0.1, vjust = 1.5,
    size = 4, color = "black", fontface = "bold",
    inherit.aes = FALSE
  ) +
  theme_bw() +
  labs(
    title = "Sensitivity Analysis: Exclusion of Bottom 10th Percentile Read-Depth Samples",
    x = "log2 Fold Change (Original)",
    y = "log2 Fold Change (Filtered - bottom 10% excluded)",
    color = "Significance (Original)"
  ) +
  theme(
    aspect.ratio = 1,
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 11)
  ) +
  coord_fixed(ratio = 1)

ggsave(file.path(results_dir, "FigureSX_Sensitivity_LowReadExclusion.pdf"),
       plot = sensitivity_plot, width = 12, height = 5)

# =============================================================================
# 11. ALPHA DIVERSITY
# =============================================================================

# Rarefy to minimum depth
physeq_rare <- rarefy_even_depth(physeq_filtered, 
                                 sample.size = min(sample_sums(physeq_filtered)))

# Remove rare taxa
physeq_rare <- prune_taxa(taxa_sums(physeq_rare) > 10, physeq_rare)

# Calculate alpha diversity metrics
alpha_metrics <- estimate_richness(physeq_rare, measures = c("InvSimpson", "Shannon"))
faith_pd <- pd(t(physeq_rare@otu_table), physeq_rare@phy_tree, FALSE)

# Prepare metadata
alpha_metadata <- meta(physeq_rare)
alpha_metadata$Shannon <- alpha_metrics$Shannon
alpha_metadata$InverseSimpson <- alpha_metrics$InvSimpson
alpha_metadata$PhylogeneticDiversity <- faith_pd$PD

# Reorder treatment levels
alpha_metadata$Treatment <- factor(
  alpha_metadata$Treatment,
  levels = c("Survivor", "Dead", "HIV")
)

# Recode early death labels for plotting
alpha_metadata$earlydeaths <- ifelse(
  alpha_metadata$earlydeaths == "OP_control", "HIV",
  ifelse(alpha_metadata$earlydeaths == "early.death", "Early death",
         ifelse(alpha_metadata$earlydeaths == "Dead", "Late death", alpha_metadata$earlydeaths))
)

treatment_colors <- c("Survivor" = "#F0E442", "Dead" = "#CC79A7", "HIV" = "#56B4E9")

# Create boxplots
plot_shannon <- ggplot(alpha_metadata, aes(x = Treatment, y = Shannon, fill = Treatment)) +
  geom_boxplot(width = 0.35, alpha = 0.3, outlier.shape = NA) +
  geom_point(position = position_jitterdodge(jitter.width = 0.2), shape = 21, color = "black", size = 2) +
  scale_fill_manual(values = treatment_colors) +
  theme_classic2() +
  ylab("Shannon") +
  geom_pwc(hide.ns = TRUE, p.adjust.method = "none", bracket.nudge.y = -0.05) +
  theme(legend.position = "none", axis.title.y = element_blank()) +
  coord_flip()

plot_invsimpson <- ggplot(alpha_metadata, aes(x = Treatment, y = InverseSimpson, fill = Treatment)) +
  geom_boxplot(width = 0.35, alpha = 0.3, outlier.shape = NA) +
  geom_point(position = position_jitterdodge(jitter.width = 0.2), shape = 21, color = "black", size = 2) +
  scale_fill_manual(values = treatment_colors) +
  theme_classic2() +
  ylab("Inverse Simpson") +
  geom_pwc(hide.ns = TRUE, p.adjust.method = "none", bracket.nudge.y = -0.05) +
  theme(legend.position = "none", axis.title.y = element_blank()) +
  coord_flip()

plot_faith <- ggplot(alpha_metadata, aes(x = Treatment, y = PhylogeneticDiversity, fill = Treatment)) +
  geom_boxplot(width = 0.35, alpha = 0.3, outlier.shape = NA) +
  geom_point(position = position_jitterdodge(jitter.width = 0.2), shape = 21, color = "black", size = 2) +
  scale_fill_manual(values = treatment_colors) +
  theme_classic2() +
  ylab("Faith's phylogenetic diversity") +
  geom_pwc(hide.ns = TRUE, p.adjust.method = "none", bracket.nudge.y = -0.05) +
  theme(legend.position = "none", axis.title.y = element_blank()) +
  coord_flip()

# =============================================================================
# 12. RAREFACTION CURVES
# =============================================================================

rarefaction_data <- list()
for (i in 1:nlevels(as.factor(physeq_filtered@sam_data$Treatment))) {
  subset_samples_temp <- subset_samples(
    physeq_filtered,
    Treatment == levels(as.factor(physeq_filtered@sam_data$Treatment))[i]
  )
  otu_temp <- data.frame(t(subset_samples_temp@otu_table))
  sample_sums_temp <- colSums(otu_temp)
  rarefaction_data[i] <- list(name = sample_sums_temp)
}
names(rarefaction_data) <- levels(physeq_filtered@sam_data$Treatment)

rarefaction_curves <- iNEXT(rarefaction_data, datatype = "abundance", nboot = 1000, knots = 100)

rarefaction_plot <- ggiNEXT(rarefaction_curves, type = 1) +
  theme_linedraw() +
  theme(
    aspect.ratio = 1,
    axis.text.x = element_text(angle = 35, hjust = 1),
    axis.title.x = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  scale_fill_manual(
    values = c("assemblage1" = "#CC79A7", "assemblage2" = "#56B4E9", "assemblage3" = "#F0E442"),
    name = "", labels = c("Dead", "HIV", "Survivor")
  ) +
  scale_color_manual(
    values = c("assemblage1" = "#CC79A7", "assemblage2" = "#56B4E9", "assemblage3" = "#F0E442"),
    name = "", labels = c("Dead", "HIV", "Survivor")
  ) +
  scale_shape_discrete(name = "", labels = c("Dead", "HIV", "Survivor"))

# =============================================================================
# 13. BETA DIVERSITY (PhILR)
# =============================================================================

physeq_beta <- physeq_filtered
physeq_beta@otu_table <- physeq_beta@otu_table + 0.5

physeq_philr <- philr(
  physeq_beta,
  part.weights = "enorm.x.gm.counts",
  ilr.weights = "blw.sqrt"
)

philr_dist <- dist(physeq_philr, method = "euclidean")

philr_pcoa <- pcoa(philr_dist, correction = "cailliez")
philr_pcoa_df <- as.data.frame(philr_pcoa$vectors[, 1:2])
colnames(philr_pcoa_df) <- paste0("PC", 1:2)
philr_pcoa_df$Treatment <- factor(
  physeq_beta@sam_data$Treatment,
  levels = c("Survivor", "Dead", "HIV")
)

beta_plot <- ggplot(philr_pcoa_df, aes(x = PC1, y = PC2, color = Treatment)) +
  geom_point(size = 2.5) +
  stat_ellipse(linetype = 15) +
  theme_bw() +
  scale_color_manual(values = treatment_colors) +
  xlab(paste("PCo1 ", round(philr_pcoa$values$Relative_eig[1] * 100, 2), "%", sep = "")) +
  ylab(paste("PCo2 ", round(philr_pcoa$values$Relative_eig[2] * 100, 2), "%", sep = ""))

# PERMANOVA and dispersion
permanova_results <- pairwise.adonis(
  as.matrix(philr_dist),
  philr_pcoa_df$Treatment,
  p.adjust.m = "BH",
  sim.method = "euclidean"
)

dispersion_test <- permutest(
  betadisper(philr_dist, philr_pcoa_df$Treatment),
  pairwise = TRUE
)
permanova_results$beta_disp <- unname(dispersion_test$pairwise$permuted)

write.xlsx(
  permanova_results,
  file.path(results_dir, "Beta_diversity_PERMANOVA.xlsx"),
  overwrite = TRUE
)

# =============================================================================
# 14. FIGURE 4: COMBINED DIVERSITY PLOTS
# =============================================================================

left_panel <- plot_grid(
  plot_shannon,
  plot_invsimpson,
  plot_faith,
  ncol = 1,
  align = "v"
)

right_panel <- plot_grid(
  rarefaction_plot,
  beta_plot,
  align = "hv",
  ncol = 1,
  labels = c("B", "C")
)

figure4 <- plot_grid(
  left_panel,
  right_panel,
  align = "v",
  labels = c("A", ""),
  rel_widths = c(1, 1)
)

ggsave(file.path(results_dir, "Figure4_Alpha_Beta_Diversity.pdf"),
       plot = figure4, width = 10, height = 8)

# =============================================================================
# 15. DISSEMINATION ANALYSIS (Figure 7)
# =============================================================================

physeq_rel <- transform_sample_counts(physeq_model, function(x) x / sum(x))

otu_rel <- as.data.frame(otu_table(physeq_rel))
if (taxa_are_rows(physeq_rel)) {
  otu_rel <- t(otu_rel)
}
tax_rel <- as.data.frame(tax_table(physeq_rel))

myco_taxa <- na.omit(rownames(tax_rel)[tax_rel$Genus == "Mycobacterium"])
if (length(myco_taxa) > 0) {
  myco_abund_rel <- rowSums(otu_rel[, myco_taxa, drop = FALSE])
} else {
  myco_abund_rel <- rep(0, nsamples(physeq_rel))
  names(myco_abund_rel) <- sample_names(physeq_rel)
}

diss_data <- data.frame(
  Sample = sample_names(physeq_rel),
  Mycobacterium = myco_abund_rel[sample_names(physeq_rel)],
  earlydeaths = sample_data(physeq_rel)$earlydeaths,
  diss_score = sample_data(physeq_rel)$diss.score3
)

diss_data$diss_score_group <- ifelse(
  diss_data$diss_score == 0,
  "Diss score = 0",
  "Diss score ≥ 1"
)
diss_data$diss_score <- as.factor(diss_data$diss_score)
diss_data$survival_status <- gsub("Dead|early.death", "Deaths", diss_data$earlydeaths)
diss_data$survival_status <- gsub("Survived", "Survivors", diss_data$survival_status)
diss_data <- diss_data[complete.cases(diss_data$diss_score), ]

plot_diss_box <- ggplot(
  diss_data,
  aes(x = diss_score, y = log(Mycobacterium + 1), fill = diss_score_group)
) +
  geom_boxplot() +
  theme_classic() +
  labs(fill = "") +
  theme(axis.title.x = element_blank(), legend.position = "bottom") +
  scale_fill_manual(values = c("Diss score ≥ 1" = "#56B4E9", "Diss score = 0" = "#009E73"))

plot_diss_surv <- ggplot(
  diss_data[diss_data$survival_status != "OP_control" & diss_data$Mycobacterium > 0, ],
  aes(x = diss_score, y = Mycobacterium, fill = survival_status)
) +
  geom_point(shape = 21, size = 3, position = position_jitter(width = 0.1)) +
  theme_classic() +
  labs(fill = "") +
  theme(axis.title.x = element_blank(), legend.position = "bottom") +
  scale_fill_manual(values = c("Survivors" = "#F0E442", "Deaths" = "#CC79A7")) +
  annotate(
    "text",
    x = 2.5, y = Inf,
    label = paste0("Trend for Deaths\np = ", round(
      jonckheereTest(diss_score ~ Mycobacterium, 
                     data = diss_data[diss_data$survival_status == "Deaths", ])$p.value, 3)),
    vjust = 1.5, fontface = "bold", size = 3
  ) +
  annotate(
    "text",
    x = 1, y = Inf,
    label = paste0("Trend for Survivors\np = ", round(
      jonckheereTest(diss_score ~ Mycobacterium, 
                     data = diss_data[diss_data$survival_status == "Survivors", ])$p.value, 3)),
    vjust = 1.5, fontface = "bold", size = 3
  )

figure7 <- ggarrange(plot_diss_box, plot_diss_surv, ncol = 2, common.legend = FALSE, align = "hv")
ggsave(file.path(results_dir, "Figure7_Dissemination.pdf"), plot = figure7, width = 8, height = 4)

# =============================================================================
# 16. MDP (MOLECULAR DEGREE OF PERTURBATION) ANALYSIS (Figure 6 & S4)
# =============================================================================

# Prepare MDP data
mdp_data <- as.data.frame(clinical_data[, 57:82])
rownames(mdp_data) <- clinical_data$studyid
mdp_data <- as.data.frame(as.matrix(mdp_data))
mdp_data[is.na(mdp_data)] <- 0

mdp_metadata <- data.frame(
  Class = clinical_data$survival.12weeks,
  Sample = clinical_data$studyid
)

# Run MDP analysis
mdp_results <- mdp::mdp(
  data = as.data.frame(t(mdp_data)),
  pdata = mdp_metadata,
  control_lab = "OPD.control"
)

# Extract MDP scores
mdp_scores <- as.data.frame(mdp_results$sample_scores$perturbedgenes)
mdp_scores$Class <- factor(
  mdp_scores$Class,
  levels = c("OPD.control", "Survived", "Died")
)

# Merge with clinical data
mdp_scores <- mdp_scores[match(clinical_data$studyid, mdp_scores$Sample),]
mdp_scores$diss.score3 <- clinical_data$diss.score3

# Add Mycobacterium abundance
myco_abund <- otu_matrix[rownames(otu_matrix) %in%  as.character(myco_taxa),]
names(myco_abund) = colnames(otu_matrix)
mdp_scores <- mdp_scores[match(names(myco_abund), mdp_scores$Sample),]
mdp_scores$Mycobacterium <- as.vector(t(myco_abund[1,])[,1])

# Recode class labels
mdp_scores$Class <- gsub("Survived", "Survivors", mdp_scores$Class)
mdp_scores$Class <- gsub("Died", "Death", mdp_scores$Class)
mdp_scores$Class <- gsub("OPD.control", "OPD controls", mdp_scores$Class)

# Order factor levels
mdp_scores$Class <- factor(mdp_scores$Class, levels = c("OPD controls", "Survivors", "Death"))

# Figure S4: MDP score by group
figureS4 <- ggplot(mdp_scores, aes(x = Class, y = log10(Score), fill = Class)) +
  geom_boxplot(width = 0.35, alpha = 0.3, outlier.shape = NA) +
  geom_point(position = position_jitterdodge(jitter.width = 0.2), shape = 21, color = "black", size = 2) +
  scale_fill_manual(values = c("Survivors" = "#F0E442", "Death" = "#CC79A7", "OPD controls" = "#56B4E9")) +
  theme_classic2() +
  ylab("MDP score") +
  geom_pwc(hide.ns = TRUE, p.adjust.method = "fdr", bracket.nudge.y = -0.05) +
  theme(
    legend.position = "none",
    axis.title.x = element_blank(),
    axis.text.x = element_text(size = 12, angle = 35, hjust = 1)
  )

# MDP vs Dissemination score
plot_mdp_diss <- ggplot(
  mdp_scores[mdp_scores$Class != "OPD controls", ],
  aes(x = diss.score3, y = log(Score), color = Class, fill = Class)
) +
  geom_point(size = 2) +
  geom_smooth(method = "lm", se = TRUE) +
  stat_cor(
    aes(label = paste(..r.label.., ..p.label.., sep = "~`,`~")),
    method = "spearman",
    label.x.npc = "left",
    label.y.npc = "top",
    show.legend = FALSE,
    size = 4
  ) +
  theme_bw() +
  labs(y = "MDP score", x = "Dissemination score") +
  theme(
    aspect.ratio = 1,
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 12)
  ) +
  scale_color_manual(values = c("Survivors" = "#F0E442", "Death" = "#CC79A7")) +
  scale_fill_manual(values = c("Survivors" = "#F0E442", "Death" = "#CC79A7"))

# MDP vs Mycobacterium
plot_mdp_myco <- ggplot(
  mdp_scores[mdp_scores$Class != "OPD controls", ],
  aes(x = log2(Mycobacterium), y = log(Score), color = Class, fill = Class)
) +
  geom_point(size = 2) +
  geom_smooth(method = "lm", se = TRUE) +
  stat_cor(
    aes(label = paste(..r.label.., ..p.label.., sep = "~`,`~")),
    method = "spearman",
    label.x.npc = "left",
    label.y.npc = "top",
    show.legend = FALSE,
    size = 4
  ) +
  theme_bw() +
  labs(y = "MDP score", x = "log2 Mycobacterium abundance") +
  theme(
    aspect.ratio = 1,
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 12)
  ) +
  scale_color_manual(values = c("Survivors" = "#F0E442", "Death" = "#CC79A7")) +
  scale_fill_manual(values = c("Survivors" = "#F0E442", "Death" = "#CC79A7"))

# Mycobacterium vs Dissemination
plot_myco_diss <- ggplot(
  mdp_scores[mdp_scores$Class != "OPD controls", ],
  aes(x = diss.score3, y = log2(Mycobacterium), color = Class, fill = Class)
) +
  geom_point(size = 2) +
  geom_smooth(method = "lm", se = TRUE) +
  stat_cor(
    aes(label = paste(..r.label.., ..p.label.., sep = "~`,`~")),
    method = "spearman",
    label.x.npc = "left",
    label.y.npc = "top",
    show.legend = FALSE,
    size = 4
  ) +
  theme_bw() +
  labs(y = "log2 Mycobacterium abundance", x = "Dissemination score") +
  theme(
    aspect.ratio = 1,
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 12)
  ) +
  scale_color_manual(values = c("Survivors" = "#F0E442", "Death" = "#CC79A7")) +
  scale_fill_manual(values = c("Survivors" = "#F0E442", "Death" = "#CC79A7"))

# Combine MDP correlation plots
figure6 <- ggarrange(
  plot_mdp_diss,
  plot_myco_diss,
  plot_mdp_myco,
  labels = c("A", "B", "C"),
  ncol = 3,
  align = "hv",
  nrow = 1,
  common.legend = TRUE,
  legend = "bottom"
)

ggsave(file.path(results_dir, "Figure6_MDP.pdf"), plot = figure6, width = 8, height = 4)

# =============================================================================
# 17. DESCRIPTIVE TABLE (Table 1)
# =============================================================================

patient_data <- data.frame(physeq_filtered@sam_data)
patient_data <- patient_data[, colnames(patient_data) %in% c(
  "studyid", "Treatment", "earlydeaths", "Sex", "age",
  "ARTstatus", "Weight", "CD4", "HIV_ViralLoadLog", "x16s.copies.ng.dna"
)]

colnames(patient_data) <- c(
  "studyid", "Treatment", "Time of Death", "Gender", "Age",
  "ART status", "Weight", "CD4 count", "Viral Load", "16S copies"
)

patient_data$`Time of Death` <- as.factor(patient_data$`Time of Death`)
patient_data$Gender <- as.factor(patient_data$Gender)
patient_data$Treatment <- as.factor(patient_data$Treatment)
patient_data$Age <- 2^as.numeric(patient_data$Age) - 1

ctrl <- tableby.control(
  test = TRUE,
  numeric.test = "kwt",
  cat.test = "chisq",
  numeric.stats = c("median", "q1q3", "Nmiss"),
  include.missings = TRUE
)

summary_table <- tableby(Treatment ~ ., data = patient_data[, -1], control = ctrl)
write2word(summary_table, file.path(results_dir, "Table1_Descriptive.docx"))

# =============================================================================
# 18. EFFECT SIZES FOR ALPHA DIVERSITY (Supplementary Table)
# =============================================================================

calculate_effect_sizes <- function(data, value_col, group_col = "Treatment") {
  df <- data.frame(value = data[[value_col]], group = data[[group_col]]) %>% na.omit()
  df$group <- as.factor(df$group)
  N <- nrow(df)
  
  kw_test <- kruskal.test(value ~ group, data = df)
  H <- kw_test$statistic
  epsilon_squared <- H / ((N^2 - 1) / (N + 1))
  
  dunn_result <- dunn_test(data = df, formula = value ~ group, p.adjust.method = "BH") %>%
    mutate(r_effect = statistic / sqrt(N))
  
  group_levels <- levels(df$group)
  pairs <- combn(group_levels, 2, simplify = FALSE)
  hl_list <- list()
  
  for (pair in pairs) {
    g1 <- pair[1]; g2 <- pair[2]
    df_pair <- df %>% filter(group %in% c(g1, g2))
    df_pair$group <- droplevels(df_pair$group)
    
    hl_row <- tryCatch({
      wt <- wilcox.test(value ~ group, data = df_pair, conf.int = TRUE, conf.level = 0.95)
      data.frame(group1 = g1, group2 = g2,
                 hl_estimate = wt$estimate,
                 hl_ci_lower = wt$conf.int[1],
                 hl_ci_upper = wt$conf.int[2])
    }, error = function(e) {
      data.frame(group1 = g1, group2 = g2,
                 hl_estimate = NA_real_, hl_ci_lower = NA_real_, hl_ci_upper = NA_real_)
    })
    hl_list[[paste(g1, g2, sep = "_")]] <- hl_row
  }
  hl_df <- bind_rows(hl_list)
  
  dunn_result %>%
    left_join(hl_df, by = c("group1", "group2")) %>%
    mutate(
      Metric = value_col,
      KW_eps2 = epsilon_squared,
      KW_H = H,
      KW_p = kw_test$p.value
    ) %>%
    select(Metric, KW_eps2, KW_H, KW_p, group1, group2, statistic, p.adj, r_effect,
           hl_estimate, hl_ci_lower, hl_ci_upper)
}

metrics <- c("Shannon", "InverseSimpson", "PhylogeneticDiversity")
results_list <- list()
for (metric in metrics) {
  cat("Calculating effect sizes for:", metric, "\n")
  results_list[[metric]] <- calculate_effect_sizes(alpha_metadata, metric)
}

final_effect_table <- bind_rows(results_list) %>%
  mutate(
    KW_eps2 = round(KW_eps2, 4),
    KW_H = round(KW_H, 2),
    KW_p = formatC(KW_p, format = "e", digits = 2),
    statistic = round(statistic, 2),
    p.adj = formatC(p.adj, format = "f", digits = 4),
    r_effect = round(r_effect, 3),
    hl_estimate = round(hl_estimate, 3),
    hl_ci_lower = round(hl_ci_lower, 3),
    hl_ci_upper = round(hl_ci_upper, 3)
  ) %>%
  mutate(
    Comparison = paste(group1, "vs", group2),
    `HL 95% CI` = ifelse(is.na(hl_ci_lower) | is.na(hl_ci_upper), "NA",
                         paste0("[", hl_ci_lower, ", ", hl_ci_upper, "]"))
  ) %>%
  select(
    Metric,
    `ε² (KW)` = KW_eps2,
    `H (KW)` = KW_H,
    `p (KW)` = KW_p,
    Comparison,
    `Dunn Z` = statistic,
    `Dunn p.adj (FDR)` = p.adj,
    `Dunn r` = r_effect,
    `HL Estimate` = hl_estimate,
    `HL 95% CI`
  ) %>%
  arrange(Metric, Comparison)

write.xlsx(
  final_effect_table,
  file.path(results_dir, "Supplementary_Table_Alpha_Diversity_Effect_Sizes.xlsx"),
  overwrite = TRUE
)

# =============================================================================
# END OF SCRIPT
# =============================================================================