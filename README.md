# spatial-ccc-decoy-audit

Decoy-calibrated audit of spatial ligand–receptor inference: code, result tables, figures and run logs for the article
**"Decoy calibration reveals limits of ligand–receptor specificity in three spatial cell–cell communication methods."**

The study builds decoys for every edge of a multilayer signalling network (swapped ligand, swapped receptor, expression-matched non-interacting genes, and homophilic self-pair decoys) and tests whether spatial communication methods prefer the real pair. It audits stMLnet on 37 Visium sections of human prefrontal cortex (GSE233208) and on stMLnet's own tutorial data, traces the result to the untruncated 1/d kernel, rebuilds the inference with a diffusion kernel and tests it against decoys with a multiple-knockoff selection rule, and repeats the audit at cellular resolution (Stereo-seq, GSE269906) and with CellChat v2 and COMMOT on both Visium datasets, including the significance calls and the top of each method's ranking.

This repository contains the scripts that produced every number and figure in the article, the result tables and figure files they wrote, the supplementary tables, and the complete log of each run.

## Contents

```
spatial-ccc-decoy-audit/
├── README.md
├── LICENSE                        MIT
├── CITATION.cff                   how to cite this repository
├── spatial-ccc-decoy-audit.Rproj  open this in RStudio; it sets the working directory to this folder
├── FIGURE_MAP.csv                 article figure -> file in figures/ -> script -> source data
├── TABLE_MAP.csv                  supplementary table -> file in tables/ -> source result tables
├── environment/
│   └── requirements_commot.txt    Python packages for the COMMOT step
├── scripts/                       00–31, run in numerical order (R; Python workers for 23 and 28)
├── results/                       result tables (csv) and figures (png, 600 dpi; pdf) as written by the scripts
├── figures/                       the article's figures under their article numbers (Fig1–Fig7, FigS1–FigS8; png and pdf)
├── tables/                        supplementary Tables S1–S21 (one csv each) and Additional_file_2_Tables_S1-S21.xlsx
└── logs/                          one complete log per script run
```

`figures/` holds copies of the figure files in `results/`, renamed to the article's numbering; `FIGURE_MAP.csv` lists the correspondence. `tables/` is written by `scripts/31_supplementary_tables.R` from the result tables; it checks the counts quoted in the article and stops on any mismatch.

## Input data (all public, no registration required)

| Data | Source |
|---|---|
| Visium, spot metadata and single-nucleus RNA-seq, human prefrontal cortex | GEO GSE233208 (Miyoshi et al., Nat Genet 2024) |
| Stereo-seq, human prefrontal cortex (cellbin) | GEO GSE269906 (Gong et al., Nat Commun 2025) |
| Supplementary Table 1 of Miyoshi et al., Nat Genet 2024 | Article page, supplementary tables workbook; see the note under "How to run" |
| stMLnet tutorial data (`ex_inputs.rda`) | Zenodo record 10901775 |
| stMLnet source and priors | github.com/SunXQlab/stMLnet, commit bfffc8f |
| CellChatDB v2 and CellChat | github.com/jinworks/CellChat, commit 75253cd |
| CollecTRI (optional, not used for any reported result) | Zenodo record 8192729 |

`00b_download_data.R`, `01_download_and_verify_coords.R`, `06_environment_priors.R` and `11_stmlnet_demo_download.R` download these files and check their integrity.

## Requirements

- R 4.4.1 (Windows 11 was used for scripts 00–17 and 21–24; scripts 09c, 18–20, 25, 26 and 28–31 were run with R 4.5.3 on Linux, with CellChat 2.2.0.9001 at the same commit, NMF 0.28, presto 1.1.0, ComplexHeatmap 2.26.1, ggplot2 4.0.3, patchwork 1.3.2 and writexl 2.0.1). Packages and versions recorded in the logs: Matrix 1.7.5, ranger 0.18.0, spacexr 2.2.1 (GitHub dmcable/spacexr), SeuratObject 5.4.0, hdf5r 1.3.16, ggplot2 4.0.3, CellChat 2.2.0.9001 (commit 75253cd). Other CRAN/Bioconductor packages used: Seurat, dplyr, tibble, patchwork, scales, jsonlite, foreach, caret, future, presto, remotes, BiocManager. `06_environment_priors.R` and `17_cellchat_decoy_audit.R` try to install what is missing; packages from GitHub (spacexr, presto, CellChat) and Bioconductor are best installed beforehand. Script 31 additionally needs `writexl`.
- Python 3.12.13 for COMMOT 0.0.3 (`environment/requirements_commot.txt`). `23_commot_decoy_audit.R` creates an isolated environment from an existing Anaconda installation and installs these exact versions. Script 28 uses the same environment (or the interpreter named by `ADSTML_PYTHON`); it was run with Python 3.12.16 and the same COMMOT, POT, scanpy, anndata, numpy and pandas versions.

## How to run

1. Open `spatial-ccc-decoy-audit.Rproj` in RStudio.
2. Optionally set environment variables (for example in `~/.Renviron`):
   - `ADSTML_PROJ_DIR`: this folder (default: the working directory set by the .Rproj file);
   - `ADSTML_DATA_DIR`: where raw downloads and intermediate `.rds` files are written (default: `data/` inside this folder);
   - `ADSTML_CONDA_ROOT`: Anaconda installation used by script 23 (default: `%USERPROFILE%/anaconda3`);
   - `ADSTML_PYTHON`: Python interpreter for scripts 28 and 28a (default: the environment created by script 23);
   - `ADSTML_WORKERS`: number of COMMOT processes in script 28.
3. Export Supplementary Table 1 of Miyoshi et al. (Nat Genet 2024; first sheet of the supplementary tables workbook, header in row 3, cells A3:T42) as `supp_tables/SuppTable1_visium_samples_raw.csv` in the data folder. Script 02 checks the sample metadata against it.
4. Source the scripts in this order: `00b`, `01`, `02`, `02b`, `02c`, `02d`, `03`–`09`, `09b`, `09c`, `10`–`17`, `21`–`26`, `18`, `19`, `28`, `28a`, `29`, `29b`, `20`, `30`, `31`. Scripts 18, 19 and 20 draw figures from the results of later-numbered scripts and therefore come after them. Each script checks that its inputs exist, stops with a message if a check fails, and writes a log to `logs/`. The scripts that draw figures compare the plotted values with the analysis results and stop on any mismatch.

The COMMOT step (23) is the longest, about 9.5 hours with 8 worker processes; it skips sections already completed if restarted. Script 28 (CellChat v2 and COMMOT on the tutorial section) took 4.3 hours with 2 processes, almost all of it COMMOT.

## Scripts

| Script | Purpose | Main outputs |
|---|---|---|
| 00_data_access_check.R | Checks that each public data source is reachable without registration (directory listings only) | log |
| 00b_download_data.R | Downloads the public input files with byte-level integrity checks | data |
| 01_download_and_verify_coords.R | Downloads the GSE233208 Visium object and verifies the spatial coordinates | data, log |
| 02_metadata_correction_qc.R | Corrects sample metadata against the study's Supplementary Table 1; recovers array coordinates; per-donor QC | results/02_metadata_qc |
| 02b_sample_identity_check.R | Checks recorded sex (XIST, Y-linked genes) and trisomy 21 against expression | results/02b_identity |
| 02c_snrna_inspect.R | Inspects the single-nucleus object; exports per-sample summaries | results/02c_snrna |
| 02d_sample_decisions.R | Applies pre-specified rules to fix sample labels and inclusion (37 sections) | results/02d_decisions |
| 03_layer_validation.R | Validates and merges the authors' layer annotations into five layers | results/03_layers |
| 04_rctd_deconvolution.R | RCTD deconvolution into seven cell types | results/04_rctd |
| 05_niche_labels.R | Niche labels used as stMLnet cell groups | results/05_niches |
| 06_environment_priors.R | Installs packages; downloads and checks CellChatDB v2, stMLnet priors and CollecTRI | log |
| 07_candidates_network.R | Candidate ligands, receptors and targets from snRNA; multilayer networks with stMLnet's module (also writes a network built with CollecTRI, which no later script uses) | results/07_network |
| 08_analysis_input.R | Assembles the analysis input | data |
| 09_decoy_knockoff.R | Builds 40 decoys per edge; decoy-calibrated inference with a diffusion kernel and the multiple-knockoff filter | results/09_decoy_knockoff |
| 09b_homophilic_decoys.R | Homophilic self-pair decoys for edges whose ligand and receptor are one gene; inference tables before the step of 09c | results/09_decoy_knockoff (09b_*) |
| 09c_response_exclusion.R | Final decoy-calibrated inference: the genes of the real pair and of its 40 decoys are removed from the response set of the edge; tables with and without this step | results/09_decoy_knockoff (09c_*) |
| 10_stmlnet_native_audit.R | stMLnet activity and random forests (authors' formulas, commit bfffc8f); replacement audit on AD cortex | results/10_stmlnet_audit |
| 11_stmlnet_demo_download.R | Downloads the stMLnet tutorial data and the authors' source files | data, log |
| 12_stmlnet_demo_audit.R | Replacement audit on the tutorial data with the authors' code | results/12_demo_audit |
| 13_power_spikein.R | Spike-in power analysis of the replacement audit | results/13_power |
| 14_kernel_ligand_identity.R | Ligand identity under the 1/d and diffusion kernels | results/14_kernel |
| 15_figures_audit.R | Figs 2–4 | results/15_figures |
| 16_stereoseq_cell_resolution.R | Stereo-seq mechanism and replacement audit | results/16_stereoseq |
| 17_cellchat_decoy_audit.R | CellChat v2 (spatial mode) with decoys added to its database | results/17_cellchat |
| 18_main_figures.R | Figs 1 and 5 | results/18_main_figures |
| 19_supp_figures.R | Figs S1–S3, S6 and S7 | results/19_supp_figures |
| 20_fig_generality.R | Fig. 6 | results/20_fig_generality |
| 21_visium_diffusion_replacement.R | Replacement audit with the diffusion kernel; composition and depth baselines; Fig. S4 | results/21_visium_diffusion |
| 22_kernel_range.R | Kernel range sensitivity; Fig. S5 | results/22_kernel_range |
| 23_commot_decoy_audit.R, 23_commot_worker.py | COMMOT with each real and decoy pair run separately; label-permutation tests | results/23_commot |
| 24_visium_cell_matched_metrics.R | Visium mechanism metrics on receptor-positive spots, defined as for Stereo-seq | results/24_visium_cell_matched |
| 25_knockoff_power.R | What the decoy-calibrated inference can detect, by signal injection, and the false discovery proportion when only some edges carry signal; Fig. S8 | results/25_knockoff_power |
| 26_export_decoy_tables.R | Exports the decoy pairs built by 09 and 09b as two tables (40 per edge for the inference, 6 per edge for the audits) | results/09_decoy_knockoff (26_*) |
| 28_tutorial_cellchat_commot.R, 28_commot_worker_prenormalized.py | CellChat v2 and COMMOT on the stMLnet tutorial section, with the authors' labels and the decoys of script 12 | results/28_tutorial_ccc |
| 28a_environment_check.R | Re-runs CellChat v2 and COMMOT on one AD cortex section in the environment of script 28 and compares with scripts 17 and 23 | results/28_tutorial_ccc (28a_*) |
| 29_call_level_summaries.R | Significance calls on matched edges with donors, edges and cell-type pairs as units, the top of each method's ranking with a label-exchange test, the decoy-calibrated inference with a detection floor, gene diversity | results/29_call_level |
| 29b_forest_sensitivity.R | Replacement audit restricted to targets with equal numbers of features and to targets that are not predictors; inventory of the forests; tutorial decoys checked against CellChatDB v2 | results/29_call_level (29b_*) |
| 30_fig_calls.R | Fig. 7 | results/30_fig_calls |
| 31_supplementary_tables.R | Assembles supplementary Tables S1–S21 from the result tables, with checks against the counts in the article | tables, TABLE_MAP.csv |

In `results/`, figure files keep the names under which the scripts wrote them (for example `figS7_forest_baselines` is Fig. S4 of the article); `figures/` and `FIGURE_MAP.csv` give the article's numbering.

## Decoys

The decoys are built by `09_decoy_knockoff.R` (40 per edge: receptor-swapped, ligand-swapped and expression-matched pairs) and `09b_homophilic_decoys.R` (homophilic self-pair decoys) with fixed seeds. Scripts 10, 13, 14, 16, 17 and 21–24 take six decoys per edge from these sets with one shared selection function (`decoy_for()`, identical in every script). `26_export_decoy_tables.R` writes them out: `results/09_decoy_knockoff/26_decoys_knockoff_AD.csv` (7,200 rows) and `26_decoys_audit_AD.csv` (1,080 rows), also given as Tables S6 and S4. Decoys for the stMLnet tutorial data are listed in `results/12_demo_audit/12_decoy_table.csv` (Table S5).

## Notes

- Scripts 00–17 and 21–24 are the versions that produced the results. For this repository their comments were translated into English and the hard-coded project and data paths at the top of each script were changed to read the environment variables above; the code itself is otherwise unchanged. Messages that these scripts write to the logs remain in Chinese, as in the original runs, so the logs in `logs/` match the code.
- Script 28 was run twice: the first run computed COMMOT; the second recomputed CellChat v2 after its cached result had been removed (values identical to the first run) and reused the COMMOT output. Both logs are kept.
- Version 1.1.2 corrects script 29. Differences between call rates that are exactly zero came out as about 1e-18 in floating point for two cell-type pairs (COMMOT against all decoys) and were counted as favouring the real pair; they are now counted as ties. The sign tests over cell-type pairs change from 11 more, 19 fewer, 0 tied (p = 0.20) to 10, 19, 1 (p = 0.14) in the AD cortex and from 11, 5, 1 (p = 0.21) to 10, 5, 2 (p = 0.30) in the tutorial section (Table S18). No other result changes. Scripts 29 and 31 were run again; the logs of both runs are kept.
- Scripts 09c, 18–20, 25, 26 and 28–31 were run with R 4.5.3 on Linux. Scripts 26, 29, 29b and 31 export, summarise and assemble the outputs of earlier scripts; 28 runs CellChat v2 and COMMOT on the tutorial section, and 28a confirms that this environment reproduces the CellChat v2 and COMMOT results of scripts 17 and 23 on one cortex section.
- Version 1.1.3 revises the analysis after an internal audit.
  - Decoy-calibrated inference (09c, new). The response set of an edge could contain the ligand or receptor of the real pair or of a decoy (at least one in 155 of 180 edges, the edge's own genes in 40), so a score could rest on a gene predicting itself. These genes are now removed for all 41 candidates of an edge. No edge is selected in the pooled sections or in any diagnostic group; CDH3–CDH3 (excitatory to inhibitory neurons), selected in v1.1.2, was driven by CDH3 as its own target. Tables without the step are kept (`09b_*` and the `incl_*` columns of `09c_*`).
  - Signal injection (25) uses the new response sets, draws the targets 20 times per setting, and adds the case in which only some edges carry signal.
  - Call rates (29, Fig. 6) compare real pairs and decoys on the same edges: the 162 non-homophilic edges with swapped and matched decoys, the 18 homophilic edges with self-pair decoys. Differences are given per donor and with bootstrap intervals over edges and cell-type pairs. The share of real pairs among the top-ranked tests is tested by exchanging labels within edges, because sections share the same edges.
  - Forests (29b, new). Inventory and sensitivity analyses of the replacement audit.
  - The figures drawn by scripts 18–20, 25 and 30 and the supplementary tables were written again; logs of earlier runs are kept.
- A few result tables written by scripts 00, 02d, 06 and 07 contain notes in Chinese; the supplementary tables in `tables/` are in English throughout.
- In the logs, local paths are replaced by placeholders (`<PROJ_DIR>`, `<DATA_DIR>`, `<HOME>`); nothing else was edited.
- Random seeds are set in the scripts.

## How to cite

Please cite the article and the archived release of this repository (see `CITATION.cff`; the DOI of the release is shown on the repository page).

## Licence

MIT (see `LICENSE`). The input data remain under the terms of their original sources.
