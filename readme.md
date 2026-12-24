# GEnie Framework

GEnie Framework is a modular, extensible Python and R bioinformatics framework designed as the foundation for 
Gene–Environment Interaction (GEI) and Genotype–Environment Association (GEA) analysis. Built around an object-oriented 
architecture (Dataset, Genome, model, and Workflow), it standardizes genomic data handling, population structure 
correction, association modeling, and downstream functional annotation so new organisms, statistical methods, and 
workflows can be integrated cleanly.

## Architecture & Design Philosophy

Rather than a rigid single-use script, GEnie Framework separates core genomic operations into four extensible base layers:
• Data Layer (datasets.py): Built on xarray and Dask (Dataset, SNPDataset, EnvDataset, SampleDataset) to handle 
out-of-core .zarr genotype arrays, region subsetting, linkage disequilibrium (LD) pruning (sgkit), genotype imputation, 
and standardized file exports (.geno, .env).
• Taxon & Annotation Layer (genomes.py): Abstract Genome base class with organism-specific subclasses 
(starting with Mosquito via malariagen_data.Ag3) to encapsulate reference contigs, inversion-aware background regions, 
and GFF/site-level feature lookups.
• Modeling Layer (models.py): Unified model interface wrapping both native Python algorithms (PCA via scikit-allel) 
and external R statistical routines (LFMM via LEA::lfmm2), allowing additional GEA/GEI models (e.g., RDA, BayPass, 
mixed models) to be plugged in consistently.
• Workflow & Reporting Layer (workflows.py, actions.py, reporting.py): Composable pipelines (PopulationWorkflow, 
GEAWorkflow) supporting both interactive CLI execution and programmatic configuration, paired with automated 
HTML/static reporting (Plotly, toytree, qmplot).

## Current Capabilities

- **Out-of-Core Genomic Processing:** 
  - Chunked .zarr loading, coordinate-based region slicing, and polymorphic site filtering.
- **Population Structure & Phylogenetics (PopulationWorkflow):**
  - Genome-wide or region-specific LD pruning (sg.ld_prune) to prevent chromosomal inversions from skewing population structure.
    - Automated sample/variant missingness QC, MAF filtering, interactive PCA scree/scatter plots, and Neighbor-Joining phylogenetic trees.
- **Genotype–Environment Association (GEAWorkflow):**
  - Fast built-in Python mode imputation or R-based ancestry-aware snmf imputation. 
  - Latent Factor Mixed Modeling (LEA::lfmm2 + lfmm2.test) with Benjamini–Hochberg (BH) FDR multiple-testing correction.
- **Automated Downstream Interpretation:**
  - Manhattan plot generation and automatic mapping of suggestive/significant loci onto reference gene annotations.

## Prerequisites & Installation


1. Python Environment

Python 3.10+ is recommended. Install core dependencies in a Conda or virtual environment. The easiest way is to use the 
environment within this github project.

2. R Environment

Ensure Rscript is available in your system PATH (in WSL/Linux environments, use a native Linux R installation rather than Windows Rscript.exe) with the required packages installed:
r
install.packages(c("tidyverse", "data.table", "BiocManager"))
BiocManager::install("LEA")

3. Interactive CLI Execution

Place your .zarr SNP dataset and .csv environmental table in Input/, then launch the pipeline from GEI_Pipeline/:
bash

4. Data
[https://drive.google.com/file/d/1DVOGbnKAonYCpo0hNyLA8nB1RlG8bL-k/view?usp=sharing
](https://drive.google.com/file/d/1DVOGbnKAonYCpo0hNyLA8nB1RlG8bL-k/view?usp=sharing)


## Full Steps Within Terminal

1. Clone the repsitory
```
git clone https://github.com/abc121998/health_data_science_fall_2026_final_project
```
2. Run this command to move to the cloned directory in the terminal
```
cd health_data_science_fall_2026_final_project
```
3. Create Virtual Environment in terminal
```
mamba env create -f environment.yml
```
4. Activate Environment. You can now run the lab3_notebook.
```
mamba activate gei-pipeline
```
5. Place your .zarr SNP dataset and .csv environmental table in Input folder. Confirm there is also Output (temporary
files between Python and R) and Report (for the final plots, tables, and reports) folders. 

6. Run the Pipeline
```angular2html
python -m GEnie_framework
```
## Extending the Framework

- Adding New Organisms: Subclass Genome in genomes.py, define self.contigs and default inversion-free regions, and implement getSignificantAnnotations() for the target species' GFF/annotation source.
- Adding New Statistical Models: Subclass model in models.py (e.g., Fst outlier analysis, Redundancy Analysis, or polygenic GEI models) and implement .run() and .getResults() to plug directly into GEAWorkflow.
- Adding New Input Formats: Extend SNPDataset.loadData() in datasets.py (e.g., VCF/BCF ingestion via sgkit.io.vcf) while preserving downstream .zarr and xarray compatibility.
