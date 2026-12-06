# Single-cell analysis code for LACO-CAR-T

Analysis code accompanying:

> **Dual CD40-CD28 co-stimulation reprograms the solid-tumour microenvironment**
> Zi et al., submitted to *Cancer Research*
> Archived on Zenodo: doi:10.5281/zenodo.24889694

This repository contains the code used for the single-cell RNA-seq and TCR-seq analyses
reported in Figure 5 and Supplementary Figure S5, and for the corresponding supplementary
tables (S1-S10), so that the computational analyses can be inspected and re-run.

---

## 1. Data

| Dataset | Accession | Use |
|---|---|---|
| scRNA-seq + TCR-seq of MC38-hCD19-neo tumours (N, C, LC) | GEO **GSE350560** | all single-cell analyses |
| MC38 CD45+ tumour immune reference | GEO **GSE234875** | label transfer |
| ImmGen reference | via celldex ImmGenData() | SingleR annotation |

Raw FASTQ files and the intermediate .h5ad / .rds objects (tens of GB) are not stored in
this repository. Processed objects can be regenerated from GSE350560 with the scripts
below; see DATA.md for the expected directory layout.

## 2. Software

Analyses were run on Windows with Python 3.12.10 and R 4.6.0.

| Python package | Version |
|---|---|
| scanpy | 1.12.3 |
| anndata | 0.13.2 |
| scvelo | 0.3.4 |
| cellrank | 2.3.2 |
| numpy | 2.5.2 |
| pandas | 3.0.5 |
| scipy | 1.16.3 |
| scikit-learn | 1.9.0 |
| leidenalg | 0.12.0 |
| igraph | 1.0.0 |
| umap-learn | 0.5.12 |
| h5py | 3.16.0 |
| loompy | 3.0.8 |
| matplotlib | 3.11.1 |

Upstream processing: Cell Ranger 7.1.0 (10x Genomics, mm10) and velocyto.

R: Seurat 5.5.0, SeuratObject 5.4.0, monocle3 1.4.27, CellChat 2.2.0.9001, SingleR 2.14.1,
celldex 1.22.0, harmony 2.0.5, Matrix 1.7.6, ggplot2 4.0.3, slingshot 2.20.0.
Run 00_environment/audit_pkgs.R to print the versions installed on your system.

## 3. Repository layout

```
LACO-CAR-T_scRNAseq/
  00_environment/     1 script(s)  Environment
  01_preprocessing/   3 script(s)  Preprocessing, QC and clustering
  02_annotation/      5 script(s)  Cell-type annotation
  03_composition_DE/  5 script(s)  Composition and differential expression
  04_velocity/        9 script(s)  RNA velocity and CellRank
  05_subset/          7 script(s)  Compartment-specific analyses (DC, Treg, myeloid, NK, gamma-delta T)
  06_tcr/             7 script(s)  TCR analysis
  07_trajectory/      4 script(s)  Trajectory inference
  08_cellchat/        2 script(s)  Cell-cell communication
  09_figures/         9 script(s)  Figure data export and panel assembly
  MANIFEST.csv        per-script metadata, inputs, outputs, figure mapping, SHA-256
  DATA.md             expected input layout and how to obtain the data
  requirements.txt    Python environment
  environment.yml     conda environment
  CHECKSUMS.txt       SHA-256 of every file
```

Scripts are numbered in execution order inside each stage.

## 4. How to run

Each script defines its own input and output paths near the top (constants named BASE,
DATA, OUT or IN_H5AD). Edit those for your system; nothing else needs configuring.

```
10x matrices
  -> laco_exp1_merged.h5ad                   (01_preprocessing/01)
  -> laco_exp1_velocity_base.h5ad            (01_preprocessing/03)
  -> annotated object                        (02_annotation)
  -> velocity, myeloid subset, CellRank      (04_velocity)
  -> per-cell and per-gene tables            (03, 05, 06, 07, 08)
  -> figure panels                           (09_figures)
```

```bash
python 01_preprocessing/01_load_qc_cluster.py
python 01_preprocessing/03_build_velocity_adata.py
python 02_annotation/03_singler_immgen.py
python 02_annotation/04_marker_hierarchy_final.py
python 04_velocity/02_scvelo_cd8.py
python 04_velocity/07_cellrank_fate.py
Rscript 08_cellchat/01_cellchat_build.R
```

## 5. Figure and table map

| Manuscript item | Analysis | Script(s) |
|---|---|---|
| Fig. 5a, b | cell-type UMAP and composition | 02_annotation/03, 02_annotation/04, 03_composition_DE/01 |
| Fig. 5c | CD8 T velocity and state composition | 04_velocity/02, 04_velocity/03 |
| Fig. 5d | clone size versus stemness-minus-exhaustion axis | 06_tcr/01, 06_tcr/02, 06_tcr/04, 03_composition_DE/04 |
| Fig. 5e | Monocle3 pseudotime density | 07_trajectory/01, 07_trajectory/02 |
| Fig. 5f | macrophage states, module scores, CellRank fate | 03_composition_DE/01, 04_velocity/07, 09_figures/01-03 |
| Fig. 5g | NK and gamma-delta T gene expression | 04_velocity/04, 05_subset/03-07, 09_figures/04 |
| Suppl. Fig. S5a-e | CD8 and myeloid velocity, DC and Treg programmes | 04_velocity, 05_subset/01-02, 09_figures/05-09 |
| Suppl. Fig. S5f | gamma-delta T IL-17/CXCL10 state | 05_subset/03, 05_subset/07 |
| Suppl. Fig. S5i | DC cross-presentation modules | 09_figures/05, 09_figures/08 |
| Suppl. Tables S1-S4 | composition, CD8 states, pseudotime, macrophage subtypes | 02, 03, 07 |
| Suppl. Table S5 | module scores by macrophage subtype | 09_figures/01 |
| Suppl. Table S6 | depth-matched DC and myeloid gene contrasts | 05_subset/01, 05_subset/02 |
| Suppl. Table S7 | CellChat totals, pathway strength, per-cell gene statistics | 08_cellchat, 03_composition_DE/05 |
| Suppl. Table S9 | CellRank fate probabilities | 04_velocity/07, 04_velocity/08 |
| Suppl. Table S10 | gene panels and scoring methods | 09_figures/01, 03_composition_DE/01 |

## 6. Notes on the analysis

- Annotation. Final labels come from a mouse marker hierarchy (Ncr1, Klrb1c, Cd3e, Cd8a,
  Cd8b1, Foxp3, Trdc) supported by SingleR/ImmGen. The scGPT human-model pass is kept for
  provenance only: mapping mouse genes to human orthologues drops Klrb1c, which misassigns
  cytotoxic CD8 T cells to NK.
- Velocity. scVelo was run in deterministic mode on spliced/unspliced counts from velocyto.
  Streamlines summarise the velocity field visually; they are not a rate estimate.
- CellRank. Fate probabilities were obtained by direct absorption from Mo-TAM cells to each
  mature TAM state rather than GPCCA, avoiding a dense Schur decomposition.
- Depth control. Expression and module statistics were computed after uniform down-sampling
  to 3,000 UMIs per cell; the DC comparison in Supplementary Table 6c used 4,000 UMIs.
- Statistics. Wilcoxon rank-sum tests with Benjamini-Hochberg correction. Composition
  percentages are cell-level, not animal-level.

## 7. Scope and limitations

- Research scripts, provided as run. They are not a packaged library and have no unit tests.
- Paths are set per script; there is no central configuration file.
- Large intermediate objects are not included. Re-running from raw FASTQ requires Cell
  Ranger, velocyto and roughly 200 GB of disk.
- Single-cell analyses of the ovarian cancer cohort from the same laboratory are a separate
  study and are not part of this repository.
- No patient-identifiable material, vector sequences or CAR constructs are included; only
  analysis code is distributed.

## 8. Contact

Correspondence: the corresponding author listed in the manuscript.

## 9. Version

v1.0.0, 2026-12-06. See MANIFEST.csv for file-level checksums.

