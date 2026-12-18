# Integrative transcriptomics reveals layer 1 astrocytes altered in schizophrenia

Code for the analyses of the paper (León et al.; preprint: https://www.biorxiv.org/content/10.1101/2024.06.27.601103v1).
Each main analysis is one R Markdown file that reads top to bottom. Open it in RStudio, set the folders at the top of the
file, and run the chunks in order. The sections name the figure panels they produce.

Data: the processed files of the anterior cingulate cortex (ACC) snRNA-seq and Visium data are on Synapse, project
syn78726945 (https://doi.org/10.7303/syn78726945), folder `Resubmission_2026_processed`: the Cell Ranger and CellBender
output of each snRNA-seq library, the Space Ranger output of each Visium section, count matrices with the nucleus and spot
annotations, and analysis tables. The sequencing reads and the Cell Ranger and Space Ranger output of 11 of the 14
snRNA-seq donors and 8 of the 12 Visium sections are in project syn61253365 (https://doi.org/10.7303/syn61253365). The
per-donor measurement tables of the histology are the Source Data files published with the paper.

## Files

| File | What it does | Figures |
|---|---|---|
| `sn_RNA_seq_analysis_DGE.Rmd` | snRNA-seq of 14 donors: CellBender input, QC and doublets, SCTransform, Azimuth labels, Harmony, cell types, composition, MAST per cell type, donor pseudobulk | Fig. 3a–c, 3f; Extended Data Fig. 3 |
| `Visium_processing_and_DGE_analysis.Rmd` | Visium of 12 sections: Space Ranger input, BANKSY domains, markers, MAST per domain, donor pseudobulk, program scores, cell2location | Fig. 1c–f, 2a–b, 2f–j, 5f; Extended Data Fig. 1 |
| `Astrocyte_subtypes.Rmd` | Astrocyte-high Visium spots and their L1 / GM / WM signatures, astrocyte subclustering, subtype naming, markers, SCZ vs CON per subtype, program score, functional axes | Fig. 4a–c, 4e; Extended Data Fig. 4 |
| `GSEA.Rmd` | fgsea on the Visium domains, the cell types, the astrocyte subtypes, and the inducer signatures | Fig. 2c, 3g, 4d, 6c |
| `GWAS_MAGMA_scDRS.Rmd` | MAGMA gene-property analysis and scDRS on the PGC3 schizophrenia GWAS, per cell type and per astrocyte subtype | Fig. 3d, 3e, 6a |
| `Ligand_receptor_Analysis.Rmd` | CellChat interactome of the layer-1 niche, donor-pseudobulk ligand–receptor test, risk in triggers versus effectors, inducer receptors | Fig. 5g–i, 6b, 6d; Supplementary Table 9 |
| `Replication_LIBD_dlPFC.Rmd` | Kwon et al. 2026 dlPFC Visium cohort (GEO GSE307403) through the same pipeline | Fig. 2j; Extended Data Fig. 2 |
| `Replication_Ruzicka.Rmd` | Ruzicka et al. 2024 prefrontal snRNA-seq cohort through the same pipeline; subclusters mapped to the ACC subtypes | Fig. 3h, 4f; Extended Data Fig. 5; Supplementary Table 8 |
| `AD_comparison.Rmd` | ACC astrocytes against the schizophrenia and Alzheimer's disease cohorts; ageing signatures; PMI | Extended Data Fig. 8a–e |
| `Histology_and_clinical.Rmd` | RNA-FISH puncta, GFAP immunohistochemistry, chimeric mouse cortex, amyloid-β / AT8, clinical correlates; runs from the Source Data workbooks | Fig. 2e, 5c–e, 6g, 6j; Extended Data Fig. 6, 7c, 7e, 7g, 8g |
| `fig2a_render_upset.py` | Draws the Fig. 2a UpSet plot from the gene sets written by the Visium file | Fig. 2a |

Micrograph panels and schematics (Fig. 1a, 2d, 5a–b, 6e–f, 6h–i; Extended Data Fig. 7a, b, d, f, h; 8f) have no code.

## Order

1. `sn_RNA_seq_analysis_DGE.Rmd`
2. `Visium_processing_and_DGE_analysis.Rmd`, sections 1–8
3. `Astrocyte_subtypes.Rmd`
4. `GSEA.Rmd`, sections 1–4
5. `Replication_LIBD_dlPFC.Rmd`
6. `Visium_processing_and_DGE_analysis.Rmd`, sections 9–11 (section 9 reads the dlPFC output; 11 reads the astrocyte object)
7. `GWAS_MAGMA_scDRS.Rmd`
8. `Ligand_receptor_Analysis.Rmd`
9. `Replication_Ruzicka.Rmd` (reads the dlPFC object of step 5 and the astrocyte object of step 3)
10. `GSEA.Rmd`, sections 5–6, and `AD_comparison.Rmd`

`Histology_and_clinical.Rmd` is independent of the others.

Every file writes its tables and objects under `results/` and reads what the earlier files wrote there.

## Folders to prepare

All paths are relative to one working folder and are set once at the top of each file.

```
sn_RNA_seq/CellBender_results/<donor>_<library>_cellbender_filtered.h5
                                                                  CellBender output per library, e.g. SCZ_09_TFHS000225_cellbender_filtered.h5
                                                                  (Synapse syn78726945, folder 01_snRNA-seq_CellRanger_CellBender)
sn_RNA_seq/donor_covariates.csv                                   Donor, Diagnosis, Sex, Age, PMI, Batch  (Supplementary Table 1; Donor as 09z, 53c, ...)
Visium/<section>/                                                 Space Ranger output per section, e.g. Visium/CON_40/
                                                                  (Synapse syn78726945, folder 03_Visium_SpaceRanger)
Visium/donor_covariates.csv                                       Donor, Diagnosis, Sex, Age, PMI  (Donor as CON_40, SCZ_17, ...)
source_data/Source_Data_*.xlsx                                    the Source Data workbooks of the paper (Histology_and_clinical.Rmd)
gwas/                                                             PGC3 schizophrenia summary statistics (European ancestry, GRCh37), NCBI37.3.gene.loc,
                                                                  g1000_eur/ and the magma binary (https://cncr.nl/research/magma/)
external/inducer/                                                 see "Inducer signatures" below
external/Ruzicka2024/                                             Ruzicka_correctedID.rds and Ruzicka2024_DataS4_DE.xlsx, see "External cohorts"
external/LIBD_GSE307403/                                          GSE307403_RAW (Space Ranger matrix, features, barcodes, tissue positions per section) and stabl_demo.csv
external/Mathys/                                                  mathys2019_suppT2_celltype_DE.xlsx (Mathys et al. 2019, Supplementary Table 2) and
                                                                  mathys2023_Ast_gpath_muscat.csv (Mathys et al. 2023, astrocyte global-pathology contrast)
```

### Inducer signatures (GSEA.Rmd, section 5; Fig. 6c)

Download the supplementary tables of the three papers and place them as:

```
external/inducer/Leng2022/41593_2022_1180_MOESM3_ESM.xlsx     Leng et al. 2022, Nat Neurosci, Supplementary Table 1
external/inducer/Leng2022/41593_2022_1180_MOESM6_ESM.xlsx     Leng et al. 2022, Supplementary Table 4
external/inducer/Hasel2021/41593_2021_905_MOESM2_ESM.xlsx     Hasel et al. 2021, Nat Neurosci, Supplementary Table 1
external/inducer/Hasel2021/41593_2021_905_MOESM8_ESM.xlsx     Hasel et al. 2021, Supplementary Table 7
external/inducer/perriot_geo/sm.txt                           GEO GSE120411 series matrix (Perriot et al. 2018)
external/inducer/perriot_geo/raw/<GSM>_*.txt                  GSE120411 per-sample count files (GEO supplementary files)
```

### External cohorts

- Ruzicka et al. 2024 (Synapse syn25922167, controlled access). `Ruzicka_correctedID.rds` is a Seurat object of their
  nuclei with Azimuth subclass labels, the broad annotation used here (`new_annotation`) and a donor identifier (`ID`) in which
  the pooled identifier SZ57 is separated by contributing cohort. It was assembled from the Synapse release with the same
  QC, SCTransform, Azimuth and Harmony steps as the ACC file; donors with fewer than 1,000 nuclei were dropped. The object is
  not redistributed because of the data-use terms. `Ruzicka2024_DataS4_DE.xlsx` is the published Data S4 of that paper.
- Kwon et al. 2026 (GEO GSE307403). The donor table `stabl_demo.csv` (brain number, diagnosis, sex, age, PMI) is
  `manuscript/tables/stabl_demo.csv` in https://github.com/LieberInstitute/spatialDLPFC_SCZ.
- Mathys et al. 2019 and 2023 are used through their published astrocyte differential-expression tables.

## What runs where

The steps that read the full objects (Seurat processing of all nuclei and spots, MAST, BANKSY on 63 dlPFC sections, the Ruzicka
object of 421,060 nuclei, cell2location, scDRS, scCODA) were run on a Linux cluster with ≥ 64 GB of memory. The code is the
same; only the memory differs. Every later section (tables, tests, figures) runs on a laptop from the saved outputs.

Command-line and Python steps are shown in `bash` and `python` chunks with `eval = FALSE` so that the R file still knits:
MAGMA (GWAS file), scDRS (GWAS file), cell2location (Visium, dlPFC and Ruzicka files), scCODA (snRNA-seq file) and the UpSet
plot (`python fig2a_render_upset.py`, needs `upsetplot` and `matplotlib`).

## Software

R 4.5.1 with Seurat 5.0.1 (5.4.0 on the cluster), SeuratObject 5.1.0, harmony 1.2.3, Banksy 1.4.0 (1.6.0 on the cluster),
SpatialExperiment 1.18.1, MAST 1.33.0 (1.36.0 on the cluster), limma 3.64.3, edgeR 4.6.3, scDblFinder 1.22.0, Azimuth 0.5.0
with humancortexref 1.0.0, CellChat 2.2.0, fgsea 1.34.2, msigdbr 26.1.0 (MSigDB 2026.1.Hs), babelgene 22.9, lme4 1.1-37,
lmerTest 3.1-3, speckle 1.8.0, vegan 2.7-5, scatterpie, scCustomize 3.0.1, EnsDb.Hsapiens.v86, data.table 1.17.8, dplyr 1.1.4,
tidyr 1.3.1, ggplot2 4.0.0, readxl 1.4.5, jsonlite 2.0.0.
Python: cell2location 0.1.5 (scvi-tools 1.3.3), scDRS 1.0.2, scCODA 0.1.9, CellBender 0.3.2. MAGMA v1.10.
Cell Ranger 6.1.2 / 8.0.1 / 9.0.0; Space Ranger 1.2.1 / 1.3.1.

## Notes

- Donor pseudobulk is the unit of inference throughout; per-spot and per-nucleus MAST tests nominate genes (Methods).
- In the snRNA-seq files, the MAST effect size is the diagnosis coefficient of the continuous component, on the natural-log
  scale of the normalised data; the column is named `avg_log2FC` / `log2FoldChange` for compatibility with the tables.
- The Visium per-domain fold change is Seurat's `avg_log2FC` (difference of mean log-normalised expression); the covariates
  enter the P value only.
- Random seeds are set where the result depends on them (fgsea, subsampling for cell2location, permutation tests).

## Licence

MIT. Please cite the paper when you use this code.
