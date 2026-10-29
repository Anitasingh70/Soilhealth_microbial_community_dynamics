# Soil health and microbial community dynamics

Reproducible R workflows accompanying a study of how contrasting soil management histories and nutrient amendments influence wheat growth, soil physicochemical properties, bacterial communities, predicted microbial functions, substrate utilisation and soil metabolomic profiles.

The experiment compares soils from conventional (C), natural (N) and organic (O) management histories, each receiving the recommended fertiliser dose (R), Jeevamrit (J) or vermicompost (V). Treatment combinations are designated, for example, `C_R` or `O_V`.

## Repository structure

```text
.
├── Soilhealth_microbial_community_dynamics.RProj
├── README.md
├── functions/
│   ├── thdada2.R                  # custom DADA2 processing helper
│   ├── taxonomy.R                 # custom taxonomy/export helper
│   └── writeFasta.R               # custom FASTA export helper
├── scripts/
│   ├── report_package_versions.R  # generate installed dependency versions
│   ├── Amplicon sequencing script.R
│   ├── figure1_wheat_soil_and_bacterial_diversity.R
│   ├── figure2_LEfSe.R
│   ├── figure3_picrust2_cnp.R
│   ├── figure4_picrust2_n_transformations.R
│   ├── figure5_ecoplate.R
│   └── figure6_metabolites.R
├── data/
│   ├── meta.csv
│   ├── allthedata_16s.csv
│   └── ... other analysis inputs and annotation tables
├── data_raw_16s/
│   ├── T1R1_R1_combined.fq.gz
│   ├── T1R1_R2_combined.fq.gz
│   ├── ... 
│   └── silva_nr99_v138.2_toSpecies_trainset.fa.gz
└── Figures/
    └── ... nitrogen-cycling schematic PNGs
```

The `scripts/` directory contains the analysis code, `functions/` is intended to hold the three original custom bioinformatics helpers, `data/` contains the processed data and annotation tables used as inputs, and `Figures/` contains the nitrogen-cycling schematic images required by Figure 4. The figure scripts create output files in `Figures/` and `Tables/` when run. File names shown above are the principal figure scripts; consult the repository for the complete contents of each directory.

## Sequence data and 16S rRNA bioinformatics

Raw 16S rRNA gene amplicon sequencing data are available from the **NCBI Sequence Read Archive (SRA), BioProject [PRJNA1469821](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1469821)**.

[`scripts/Amplicon sequencing script.R`](scripts/Amplicon%20sequencing%20script.R) documents the workflow used to process sequencing reads into `data/allthedata_16s.csv`, including:

1. Read filtering and primer trimming using **Cutadapt**.
2. Amplicon sequence variant (ASV) inference with **DADA2**.
3. Taxonomic assignment against **SILVA v138.2**.
4. Genus-level agglomeration using **phyloseq** (`tax_glom`).
5. Filtering of non-bacterial, chloroplast, mitochondrial, potential contaminant and unexpected-length sequences.

**Re-running the raw-read workflow:** The reproducible 16S amplicon sequencing pipeline (`scripts/Amplicon_sequencing_reproducible.R`) processes paired-end FASTQ files from `data_raw_16s/` using Cutadapt for primer trimming, DADA2 for sequence processing and SILVA v138.2 for taxonomic assignment. Custom helper functions (`functions/thdada2.R`, `functions/taxonomy.R` and `functions/writeFasta.R`) are loaded using project-relative paths. To reproduce the workflow, users must obtain the raw sequencing data from [NCBI SRA BioProject PRJNA1469821](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1469821), download the SILVA reference database and install Cutadapt and the required R packages. The pipeline performs genus-level aggregation and sequence filtering before exporting the final dataset to `data/allthedata_16s.csv`. This processed file is also provided in the repository, allowing downstream analyses to be reproduced without reprocessing the raw sequencing reads.

## Downstream analyses

| Script | Principal analyses |
| --- | --- |
| `figure1_wheat_soil_and_bacterial_diversity.R` | Wheat growth, soil properties, bacterial alpha diversity, class-level composition and genus-level dbRDA |
| `figure2_LEfSe.R` | LEfSe differential-abundance analysis and taxonomic visualisation |
| `figure3_picrust2_cnp.R` | PICRUSt2-predicted carbon-, nitrogen- and phosphorus-related EC functions and fold-change heatmap |
| `figure4_picrust2_n_transformations.R` | Selected nitrogen-cycling functions, between-group comparisons and nitrogen-cycle schematics |
| `figure5_ecoplate.R` | Biolog EcoPlate substrate-specific area under the curve (AUC), substrate rankings and multivariate profiles |
| `figure6_metabolites.R` | LC–MS feature filtering, PCA, factorial analysis and metabolite heatmap |

PICRUSt2 analyses use predicted enzyme commission (EC) abundances and curated annotation files in `data/`. The scripts match sample identifiers to the experimental groups using `data/meta.csv`. Predicted functions represent **inferred functional potential**, not direct measurements of functional gene expression or enzyme activity.

## Software requirements and package versions

The following versions were recorded from the supplied `R_package_versions.csv` and `R_sessionInfo.txt`, captured in an **R 4.6.1** environment on **macOS Sequoia 15.7.9 (Apple Silicon, aarch64)**. All listed packages were installed at the time of the report. This is a **current environment snapshot**, not necessarily the software environment originally used to generate the manuscript results.

| Package | Installed version | Purpose |
| --- | --- | --- |
| `ape` | `5.8.1` | Phylogenetic tree structure (Figure 2) |
| `BiocManager` | `1.30.27` | Bioconductor package installation |
| `Biostrings` | `2.80.1` | Sequence and primer handling |
| `cowplot` | `1.2.0` | Figure assembly and legends |
| `dada2` | `1.40.0` | ASV inference and filtering |
| `dplyr` | `1.2.1` | Data manipulation |
| `emmeans` | `2.0.4` | Estimated marginal means and contrasts |
| `FSA` | `0.10.1` | Dunn post hoc tests |
| `geomtextpath` | `0.2.0` | Curved cladogram labels |
| `ggdendro` | `0.2.0` | Dendrogram plotting |
| `ggimage` | `0.3.8` | Nitrogen-cycle schematics |
| `ggplot2` | `4.0.3` | Data visualisation |
| `ggrepel` | `0.9.8` | Non-overlapping ordination labels |
| `ggtree` | `4.2.0` | Taxonomic cladogram |
| `ggtreeExtra` | `1.22.1` | Cladogram annotation rings |
| `gtable` | `0.3.6` | Heatmap layout manipulation |
| `microeco` | `2.4.0` | LEfSe analysis |
| `multcomp` | `1.4.32` | Post hoc inference and letter displays |
| `multcompView` | `0.1.12` | Compact letter displays |
| `patchwork` | `1.3.2` | Figure assembly |
| `pheatmap` | `1.0.13` | Heatmaps |
| `phyloseq` | `1.56.0` | Genus-level agglomeration |
| `rcompanion` | `2.5.4` | Significance letters |
| `ShortRead` | `1.70.0` | FASTQ handling |
| `tibble` | `3.3.1` | Data manipulation |
| `tidyr` | `1.3.2` | Data reshaping |
| `tidyverse` | `2.0.0` | R data-analysis package suite |
| `vegan` | `2.7.5` | Diversity, ordination and permutation testing |
| `beepr` | `2.0` | Completion notifications |
| `stats` | `4.6.1` | R statistical functions (bundled) |
| `utils` | `4.6.1` | R utilities (bundled) |
| `grid` | `4.6.1` | Graphics layout (bundled) |
| `grDevices` | `4.6.1` | Graphics devices (bundled) |

**External software and databases:** The analysis also uses PICRUSt2 **2.5.2**, Cutadapt **4.9** and SILVA **v138.2**.

## Getting started

1. Clone or download the repository.
2. Open **`Soilhealth_microbial_community_dynamics.RProj`** in RStudio. This sets the project root as the working directory so that relative paths such as `data/meta.csv` and `Figures/` resolve correctly.
3. Install the packages required by the script(s) you intend to run. Dependencies are declared near the beginning of each script; some Bioconductor packages need to be installed using `BiocManager`.
4. Run the relevant script from the project root, for example:

   ```r
   source("scripts/figure1_wheat_soil_and_bacterial_diversity.R")
   ```

5. Review figures written to `figures/` and result tables written to `tables/`.

**Note on working directories:** The downstream scripts use paths relative to the project root. Open the `.RProj` file before running them; do not set the working directory to `scripts/`. The raw-read amplicon script requires additional path configuration as described above.

## Data availability and citation

Raw amplicon sequence data: **NCBI SRA BioProject PRJNA1469821** ([BioProject record](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1469821)). Processed analysis inputs and scripts are provided in this repository.

If using these data or workflows, please cite the accompanying publication and the SRA accession. **[Add publication citation and DOI when available.]**

## Contact

For questions about the analyses, please use the repository's GitHub Issues page or the contact details provided in the accompanying publication.
