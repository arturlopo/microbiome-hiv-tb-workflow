# Microbiome Analysis Workflow — HIV/TB Cohort Study

Complete R analysis pipeline for 16S rRNA microbiome data from a HIV/TB cohort,
including quality control, contamination removal, alpha and beta diversity,
differential abundance (DESeq2), dissemination analysis, and integration with
immunological markers via the Molecular Degree of Perturbation (MDP).

---

## Authors

- **Artur Trancoso Lopo de Queiroz**
- **Tiago Feitosa Mota**

---

## Repository structure

```
.
├── GitCode.R                     # Main analysis script
├── README.md                     # This file
├── CITATION.cff                  # Citation metadata (optional)
├── data/                         # Input data (NOT included — see below)
│   ├── table.qza
│   ├── taxonomy_silvaV3V4_99.qza
│   ├── fasttree-tree.qza
│   ├── mapping.txt
│   ├── Clinical_metadata.txt
│   └── EarlyMetadata.txt
└── results/                      # Output folder (created automatically)
```

> **Note:** Raw sequencing data and clinical metadata are not distributed in
> this repository due to participant privacy and data-sharing restrictions.
> De-identified data may be available from the corresponding author upon
> reasonable request and subject to institutional ethics approval.

---

## Input files

| File | Description |
|------|-------------|
| `table.qza` | QIIME2 feature table (ASV counts) |
| `taxonomy_silvaV3V4_99.qza` | QIIME2 taxonomy assignment (SILVA v3–v4, 99%) |
| `fasttree-tree.qza` | QIIME2 phylogenetic tree (FastTree) |
| `mapping.txt` | QIIME2 sample metadata |
| `Clinical_metadata.txt` | Clinical variables (ART status, CD4, viral load, etc.) |
| `EarlyMetadata.txt` | Early/late death outcome classification |

---

## Software requirements

R ≥ 4.3.0 was used. Package versions declared in the script header:

| Package | Version | Purpose |
|---------|---------|---------|
| qiime2R | 0.99.6 | QIIME2 import |
| phyloseq | 1.54.0 | Microbiome data structures |
| dplyr | 1.1.4 | Data manipulation |
| tibble | 3.3.0 | Data frames |
| tidyr | 1.3.0 | Data tidying |
| ComplexHeatmap | 2.26.0 | Heatmaps |
| microbiome | 1.32.0 | Microbiome utilities |
| ape | 5.8.1 | Phylogenetics |
| picante | 1.8.2 | Phylogenetic diversity |
| iNEXT | 3.0.2 | Rarefaction curves |
| vegan | 2.7.2 | Community ecology |
| philr | 1.36.0 | PhILR transformation |
| DESeq2 | 1.50.2 | Differential abundance |
| glmGamPoi | 1.12.0 | Efficient GLM fitting |
| ggplot2 | 4.0.0 | Plotting |
| ggpubr | 0.6.2 | Publication-ready plots |
| ggrepel | 0.9.5 | Label repulsion |
| cowplot | 1.1.3 | Plot arrangement |
| easyGgplot2 | 1.0.0 | Multi-plot helper |
| decontam | 1.20.0 | Contaminant identification |
| microViz | 0.12.0 | Microbiome visualization |
| openxlsx | 4.2.5.2 | Excel export |
| arsenal | 3.6.3 | Summary tables |
| rstatix | 0.7.2 | Effect sizes and Dunn's test |
| PMCMRplus | 1.9.10 | Jonckheere–Terpstra test |
| mdp | ≥ 1.0.0 | Molecular Degree of Perturbation |

Install all dependencies with:

```r
install.packages(c("dplyr", "tibble", "tidyr", "ape", "vegan",
                   "ggplot2", "ggpubr", "ggrepel", "cowplot",
                   "openxlsx", "rstatix"))

if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install(c("phyloseq", "ComplexHeatmap", "microbiome",
                       "picante", "iNEXT", "philr", "DESeq2",
                       "glmGamPoi", "decontam", "microViz", "mdp"))

# qiime2R, arsenal, easyGgplot2 and PMCMRplus may require GitHub/CRAN
# install.packages("arsenal")
# install.packages("PMCMRplus")
# remotes::install_github("jbisanz/qiime2R")
```

---

## How to run

1. Clone the repository and place the six input files in a `data/` folder
   at the project root (see table above).
2. Open `GitCode.R` in RStudio.
3. Set the working directory to the project root, or edit the `setwd()` line
   at the top of the script (commented by default).
4. Run the script sequentially. Results are written to `results/`.

```r
source("GitCode.R")
```

Runtime is approximately 1–2 hours on a standard laptop (8 cores, 16 GB RAM),
dominated by `DESeq2`, `iNEXT`, and `philr` steps.

---

## Key analysis parameters

### Quality control and filtering

- **Zero-count removal:** ASVs with total count = 0 and samples with total
  count = 0 removed.
- **`Incertae_Sedis` removal:** ASVs assigned to genus *Incertae Sedis* removed.
- **Decontamination (`decontam`, prevalence method):**
  - Proxy negative controls: samples with < 1,000 total reads.
  - Prevalence threshold: 0.5.
  - Normalization: `normalize = TRUE`.
- **Prevalence filter:** ASVs retained if present in ≥ 15% of samples
  and with total count ≥ 20 reads.

### DESeq2 differential abundance

- **Model:** `~ Treatment + HIV_ViralLoadLog + ARTstatus + CD4 + age + Sex`
  (covariates: log viral load, ART status, log2 CD4, log2 age, sex).
- **Fit type:** `glmGamPoi`.
- **Test:** Wald.
- **Shrinkage:** `ashr`.
- **Multiple-testing correction:** Benjamini–Hochberg (BH).
- **Significance:** `padj < 0.05` and `|log2FC| > 1` (some contrasts use
  `|log2FC| > 1.4`; see script).
- **Contrasts:**
  - Dead vs Survivor
  - Survivor vs HIV
  - Dead vs HIV
  - Early death vs Survivor
  - Late death vs Survivor

### Sensitivity analysis (Supplementary Figure S4)

- Excludes samples below the **10th percentile** of total read depth.
- Same DESeq2 model and covariates as the primary analysis.
- Spearman correlation of log2FC (original vs filtered) per contrast.
- Significance thresholds: `padj < 0.05`, `|log2FC| > 1.4`.

### Alpha diversity

- **Rarefaction:** to minimum sample depth (`rarefy_even_depth`).
- **Rare taxa:** ASVs with total count ≤ 10 removed after rarefaction.
- **Metrics:** Shannon, Inverse Simpson, Faith's phylogenetic diversity.
- **Pairwise tests:** Wilcoxon with FDR correction (`geom_pwc`).

### Beta diversity

- **Transformation:** PhILR (`part.weights = "enorm.x.gm.counts"`,
  `ilr.weights = "blw.sqrt"`), with 0.5 pseudocount.
- **Distance:** Euclidean on ILR coordinates.
- **Ordination:** PCoA with Cailliez correction.
- **Group test:** pairwise PERMANOVA (BH-adjusted) with `vegan::adonis2`.
- **Dispersion:** `betadisper` + `permutest`.

### Dissemination analysis (Figure 7)

- Relative abundance of *Mycobacterium* per sample.
- Dissemination score (`diss.score3`) stratified as 0 vs ≥ 1.
- Trend tests: Jonckheere–Terpstra (`PMCMRplus::jonckheereTest`).

### MDP (Molecular Degree of Perturbation, Figure 6 & S4)

- **Mediators (28):** IL-1β, IL-1ra, IL-2, IL-4, IL-5, IL-6, IL-7, IL-8,
  IL-9, IL-10, IL-12p70, IL-13, IL-15, IL-17, eotaxin, FGF-basic, G-CSF,
  GM-CSF, IFN-γ, IP-10, MCP-1/MCAF, MIP-1α, MIP-1β, PDGF-BB, RANTES,
  TNF-α, VEGF, TGF-β1.
- **Reference group:** OPD controls (`control_lab = "OPD.control"`).
- **Standardization:** median + MAD (modified z-score; `mdp` default).
- **Threshold:** |z| < 2 set to zero (`std = 2`).
- **Sample score:** mean of thresholded absolute z-scores across mediators
  (`sample_scores$perturbedgenes`).
- **Missing values:** handled with `na.rm = TRUE`; no imputation.
- **Between-group test:** two-sided Wilcoxon rank-sum test (Mann–Whitney).
  Comparisons against the OPD reference are deliberately excluded because
  the reference defines the standardization and would be tautologically
  significant.

### Descriptive table (Table 1)

- Built with `arsenal::tableby`.
- Continuous: Kruskal–Wallis; categorical: chi-square.
- Median and IQR reported; missing values included.

### Effect sizes (Supplementary Table)

- Kruskal–Wallis ε².
- Dunn's post-hoc (BH) with r effect size.
- Hodges–Lehmann estimate with 95% CI (pairwise Wilcoxon).

---

## Output files

| File | Content |
|------|---------|
| `results/Supplementary_Table_Contaminant_Profile.xlsx` | Suspect-genera profile and read depth by group |
| `results/Figure4_Alpha_Beta_Diversity.pdf` | Alpha/beta diversity panel |
| `results/Figure5_Differential_Abundance_Death.pdf` | DESeq2 log2FC barplots |
| `results/Figure6_MDP.pdf` | MDP correlations |
| `results/Figure7_Dissemination.pdf` | Dissemination vs *Mycobacterium* |
| `results/FigureSX_Sensitivity_LowReadExclusion.pdf` | Low-read sensitivity analysis |
| `results/Beta_diversity_PERMANOVA.xlsx` | PERMANOVA and dispersion results |
| `results/Table1_Descriptive.docx` | Descriptive table |
| `results/Supplementary_Table_Alpha_Diversity_Effect_Sizes.xlsx` | Effect sizes |

---

## Reproducibility notes

- A fixed random seed is **not** required for any step; all analyses are
  deterministic given the input data (rarefaction uses `set.seed` internally —
  set `set.seed(123)` before `rarefy_even_depth()` if bit-exact reproducibility
  is required).
- `decontam`, `iNEXT` (bootstrap) and `DESeq2` (shrinkage) may produce
  negligible numerical differences across package versions; the versions
  listed above are the ones used for the manuscript.
- Input `.qza` files are QIIME2 artifacts; they can be regenerated from raw
  FASTQ using the QIIME2 pipeline (DADA2, SILVA v3–v4 classifier, FastTree).

---

## Citation

If you use this code, please cite:

> de Queiroz, A. T. L., & Mota, T. F. (2026). *Microbiome analysis workflow

and the associated manuscript.

---

## License

This code is released under the **MIT License** (see `LICENSE` file).
Clinical and sequencing data are not covered by this license.

---

## Contact

For questions about the code, please open an issue on GitHub or contact:

- Artur Trancoso Lopo de Queiroz — artur.queiroz@fiocruz.br	
- Tiago Feitosa Mota — tiagofmotavet@gmail.com
