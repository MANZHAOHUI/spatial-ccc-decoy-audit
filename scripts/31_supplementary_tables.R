# =============================================================================
# 31_supplementary_tables.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: assemble the supplementary tables of the article (Additional file 2, Tables S1-S21) from the
#          result tables written by scripts 02-29. No new analysis is done: every value is copied from a
#          result table, and the script stops if a count stated in the article is not reproduced.
# Input:  PROJ_DIR/results/ (csv files of scripts 02, 02d, 07, 09c, 12-14, 16, 17, 19, 21-26, 28, 29 and 29b; run after 28-30).
# Output: PROJ_DIR/tables/Table_S01 ... Table_S21 (csv, one per table),
#         PROJ_DIR/tables/Additional_file_2_Tables_S1-S21.xlsx (one sheet per table plus a contents sheet),
#         PROJ_DIR/TABLE_MAP.csv (table -> source files); log.
# Environment: R 4.2 or later with the package writexl. Run the whole script with the Source button.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
RES_DIR  <- file.path(PROJ_DIR, "results")
OUT_DIR  <- file.path(PROJ_DIR, "tables")
LOG_DIR  <- file.path(PROJ_DIR, "logs")
XLSX_FILE <- file.path(OUT_DIR, "Additional_file_2_Tables_S1-S21.xlsx")
MAP_FILE  <- file.path(PROJ_DIR, "TABLE_MAP.csv")

if (!requireNamespace("writexl", quietly = TRUE)) {
  stop("Package 'writexl' is required: install.packages(\"writexl\")")
}
if (!dir.exists(RES_DIR)) {
  stop("Result directory not found: ", RES_DIR)
}
for (d in c(OUT_DIR, LOG_DIR)) {
  if (!dir.exists(d)) {
    dir.create(d, recursive = TRUE)
  }
  if (!dir.exists(d)) {
    stop("Could not create directory; check that the path is writable: ", d)
  }
}

# ---- Log --------------------------------------------------------------------
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "31_supplementary_tables_%Y%m%d_%H%M%S.log"))
LOG_CON <- file(LOG_FILE, open = "a", encoding = "UTF-8")
log_msg <- function(...) {
  txt <- paste0(format(Sys.time(), "[%H:%M:%S] "), paste0(..., collapse = ""), "\n")
  cat(txt)
  cat(txt, file = LOG_CON)
  flush(LOG_CON)
}
check <- function(cond, what) {
  if (!isTRUE(cond)) {
    log_msg("Check FAILED: ", what)
    close(LOG_CON)
    stop("Check failed: ", what)
  }
  log_msg("Check passed: ", what)
}
rd <- function(...) {
  f <- file.path(RES_DIR, ...)
  if (!file.exists(f)) {
    close(LOG_CON)
    stop("Input file not found: ", f)
  }
  read.csv(f, stringsAsFactors = FALSE, check.names = FALSE, encoding = "UTF-8")
}
log_msg("Log file: ", LOG_FILE)
log_msg("R version: ", R.version.string)
log_msg("writexl ", as.character(utils::packageVersion("writexl")))

TAB <- list()   # name -> list(title, note, data, source)
add_table <- function(id, title, note, data, source) {
  TAB[[id]] <<- list(title = title, note = note, data = data, source = source)
  log_msg(id, ": ", nrow(data), " rows x ", ncol(data), " columns")
}

# ---- Table S1: Visium sections and sample curation ---------------------------
s  <- rd("02d_decisions", "02d_sample_table.csv")
qc <- rd("02_metadata_qc", "02_donor_qc.csv")
check(nrow(s) == 39 && sum(s$in_primary) == 37, "39 Visium sections, 37 in the primary analysis")
s <- merge(s, qc[, c("Sample", "n_spots", "median_nFeature")], by = "Sample", sort = FALSE)
swapped <- s$donor_id != s$donor_id_recorded
partner <- s$Sample[match(s$donor_id, s$donor_id_recorded)]
note <- ifelse(swapped, paste0("Donor identity exchanged with ", partner),
               ifelse(s$Sex == s$Sex_expr, "Recorded sex confirmed by expression",
                      "Recorded sex contradicted by expression; no reciprocal partner"))
check(sum(swapped) == 8, "donor identities exchanged in eight sections of one capture batch")
excl <- ifelse(s$in_primary, "",
               ifelse(s$Sex != s$Sex_expr, "Donor identity could not be verified",
                      paste0("Low detection (median ", round(s$median_nFeature), " detected genes per spot)")))
check(sum(excl == "Donor identity could not be verified") == 1 &&
        sum(excl == "Low detection (median 398 detected genes per spot)") == 1,
      "two excluded sections: one unverifiable identity, one with a median of 398 detected genes per spot")
t1 <- data.frame(section = s$Sample, diagnosis = s$Diagnosis, slide = s$Slide, capture_area = s$CaptureArea,
                 capture_batch = s$block, donor_recorded = s$donor_id_recorded, donor_assigned = s$donor_id,
                 sex_of_assigned_donor = s$Sex, sex_from_expression = s$Sex_expr,
                 n_spots = s$n_spots, median_genes_per_spot = s$median_nFeature,
                 curation = note, in_primary_analysis = s$in_primary, exclusion_reason = excl,
                 stringsAsFactors = FALSE)
t1 <- t1[order(t1$capture_batch, t1$section), ]
add_table("S1", "Visium sections of GSE233208 and sample curation",
          paste0("One row per section. diagnosis: Control, earlyAD (early-stage AD), AD (late-stage sporadic AD), AD_DS (Down syndrome-associated AD). ",
                 "donor_recorded: donor in the study's Supplementary Table 1; donor_assigned: donor used here after curation. ",
                 "sex_from_expression: sex called from XIST and Y-linked gene expression. n_spots and median_genes_per_spot: spots and median detected genes per spot in the processed object."),
          t1, "results/02d_decisions/02d_sample_table.csv; results/02_metadata_qc/02_donor_qc.csv")

# ---- Table S2: network size ---------------------------------------------------
n <- rd("07_network", "07_network_size.csv")
st <- n[n$prior == "stMLnet_TFTG", ]
check(nrow(st) == 42 && sum(st$LR) == 180 && sum(st$LR > 0) == 30, "stMLnet prior: 42 sender-receiver pairs, 30 with edges, 180 edges")
n <- st[, names(st) != "prior"]
names(n) <- c("cell_type_pair", "sender", "receiver", "n_ligand_receptor_edges", "n_receptors", "n_transcription_factors", "n_targets")
add_table("S2", "Size of the multilayer network for every sender-receiver cell-type pair",
          "Counts are ligand-receptor edges, receptors, transcription factors and downstream targets connected by stMLnet's network module.",
          n, "results/07_network/07_network_size.csv")

# ---- Table S3: the 180 edges ----------------------------------------------------
e <- rd("09_decoy_knockoff", "09c_edges_all.csv")
check(nrow(e) == 180 && sum(e$class == "secreted") == 97 && sum(e$class == "contact") == 83, "180 edges: 97 secreted, 83 contact-dependent")
check(sum(e$ligand == e$receptor) == 18, "18 homophilic edges")
t3 <- e[order(e$receiver, e$sender, e$ligand, e$receptor), c("edge", "sender", "ligand", "receptor", "receiver", "class", "incl_n_tg", "n_tg")]
t3$homophilic <- t3$ligand == t3$receptor
names(t3)[names(t3) == "incl_n_tg"] <- "n_downstream_targets"
names(t3)[names(t3) == "n_tg"] <- "n_targets_scored"
add_table("S3", "The 180 ligand-receptor edges of the AD cortex network",
          "class: secreted (includes extracellular-matrix pairs) or contact-dependent. n_downstream_targets: targets downstream of the receptor that are detected in the pooled sections. n_targets_scored: targets used to score the edge in the decoy-calibrated inference, after removing every gene that is a ligand or receptor of the edge or of one of its 40 decoys. homophilic: ligand and receptor are the same gene. Cell types: ASC astrocytes, EX excitatory neurons, INH inhibitory neurons, MG microglia, ODC oligodendrocytes, OPC oligodendrocyte precursors, VASC vascular cells.",
          t3, "results/09_decoy_knockoff/09c_edges_all.csv")

# ---- Tables S4-S6: decoys -------------------------------------------------------
au <- rd("09_decoy_knockoff", "26_decoys_audit_AD.csv")
check(nrow(au) == 1080 && all(table(au$edge) == 6), "audit decoys: six per edge, 1,080 rows")
add_table("S4", "Decoy pairs used in the audits of the AD cortex (six per edge)",
          "Used for the replacement audit, the kernel comparison, Stereo-seq, CellChat v2 and COMMOT. decoy_type: swap_receptor (real ligand, another candidate receptor of the receiving type), swap_ligand (another candidate ligand of the sending type, real receptor), matched (expression-matched genes that are neither ligands nor receptors), homophilic (self-pair of a matched gene, for homophilic edges).",
          au, "results/09_decoy_knockoff/26_decoys_audit_AD.csv")
dm <- rd("12_demo_audit", "12_decoy_table.csv")
check(sum(dm$type == "real") == 767 && sum(dm$type != "real") == 4602, "tutorial data: 767 real pairs and 4,602 decoys")
names(dm) <- c("pair", "real_pair", "type", "forest", "sender", "receiver")
dm$in_CellChatDB_v2 <- dm$pair %in% rd("12_demo_audit", "12_pairs_in_CellChatDB.csv")$pair
check(identical(dm$pair[dm$type != "real" & dm$in_CellChatDB_v2], "APP_SORL1"), "one tutorial decoy, APP-SORL1, is listed in CellChatDB v2")
add_table("S5", "Real pairs and decoys of the stMLnet tutorial data",
          "pair: ligand_receptor used as feature; real_pair: the real pair it stands for; type: real, swap_receptor, swap_ligand or matched; forest: 0 for the forest with real pairs, 1-6 for the replacement forest in which the decoy is used. Decoys were required to be absent from the ligand-receptor list distributed with stMLnet; in_CellChatDB_v2: the pair is listed in CellChatDB v2 (one decoy, APP_SORL1).",
          dm, "results/12_demo_audit/12_decoy_table.csv")
ko <- rd("09_decoy_knockoff", "26_decoys_knockoff_AD.csv")
check(nrow(ko) == 7200 && all(table(ko$edge) == 40), "inference decoys: 40 per edge, 7,200 rows")
add_table("S6", "Decoy pairs used in the decoy-calibrated inference (40 per edge)",
          "decoy_type as in Table S4; homophilic_matched: self-pair of a matched gene. Non-homophilic edges have 20 swapped and 20 expression-matched decoys.",
          ko, "results/09_decoy_knockoff/26_decoys_knockoff_AD.csv")

# ---- Table S7: Stereo-seq sections ------------------------------------------------
sq <- rd("16_stereoseq", "16_sample_qc_celltypes.csv")
types <- c("EX", "INH", "ASC", "ODC", "OPC", "MG", "VASC")
check(nrow(sq) == 12 && sum(sq$n_cells) == 398741 && sum(sq[, types]) == 289106, "Stereo-seq: 12 sections, 398,741 nuclei, 289,106 assigned")
names(sq)[1:5] <- c("section", "n_nuclei", "median_genes_per_nucleus", "median_umi_per_nucleus", "median_nearest_neighbour_um")
add_table("S7", "Stereo-seq sections of GSE269906: quality control and cell-type assignment",
          "Nuclei with at least 150 detected genes. Columns EX to VASC: nuclei assigned to each cell type from marker genes; unassigned: nuclei not assigned.",
          sq, "results/16_stereoseq/16_sample_qc_celltypes.csv")

# ---- Table S8: software -----------------------------------------------------------
sw <- data.frame(
  software = c("R", "Matrix", "ranger", "spacexr (RCTD)", "SeuratObject", "hdf5r", "ggplot2", "CellChat", "stMLnet",
               "Python", "COMMOT", "POT", "scanpy", "anndata", "numpy", "pandas",
               "R", "Matrix", "CellChat", "NMF", "presto", "ComplexHeatmap", "ggplot2", "patchwork", "writexl",
               "Python", "COMMOT", "POT", "scanpy", "anndata", "numpy", "pandas"),
  version = c("4.4.1", "1.7.5", "0.18.0", "2.2.1", "5.4.0", "1.3.16", "4.0.3", "2.2.0.9001 (commit 75253cd)", "commit bfffc8f",
              "3.12.13", "0.0.3", "0.9.4", "1.10.4", "0.10.9", "1.26.4", "2.1.4",
              "4.5.3", "1.7.5", "2.2.0.9001 (commit 75253cd)", "0.28", "1.1.0", "2.26.1", "4.0.3", "1.3.2", "2.0.1",
              "3.12.16", "0.0.3", "0.9.4", "1.10.4", "0.10.9", "1.26.4", "2.1.4"),
  platform = c(rep("Windows 11 (scripts 00-17 and 21-24)", 16), rep("Linux (scripts 09c, 18-20, 25, 26 and 28-31)", 16)),
  used_for = c("all analyses of scripts 00-17 and 21-24 except COMMOT", "sparse matrices", "random forests", "deconvolution", "reading the Visium and single-nucleus objects",
               "reading Stereo-seq cell-bin files", "Figs 2-4, S4 and S5", "ligand-receptor database (CellChatDB v2) and CellChat v2 audit",
               "network module, activity and importance functions", "COMMOT", "COMMOT audit", "optimal transport (COMMOT dependency)",
               "COMMOT dependency", "COMMOT dependency", "COMMOT dependency", "COMMOT dependency",
               "final decoy-calibrated inference and signal injection, tutorial CellChat v2 run, call-level and forest summaries, tables, Figs 1, 5-7, S1-S3 and S6-S8", "sparse matrices", "CellChat v2 on the tutorial section and environment check",
               "CellChat dependency", "CellChat dependency", "CellChat dependency", "Figs 1, 5-7, S1-S3 and S6-S8", "Figs 1, 5-7, S1-S3 and S6-S8", "Additional file 2",
               "COMMOT", "COMMOT on the tutorial section and environment check", "optimal transport (COMMOT dependency)",
               "COMMOT dependency", "COMMOT dependency", "COMMOT dependency", "COMMOT dependency"),
  stringsAsFactors = FALSE)
add_table("S8", "Software versions", "Versions recorded in the run logs. Scripts 26 and 28-31 were run with the same CellChat commit and the same COMMOT, POT, scanpy, anndata, numpy and pandas versions as scripts 17 and 23; script 28a checks that this environment reproduces their results on one section.", sw, "logs/")

# ---- Table S9: ligand identity under the two kernels --------------------------------
k14 <- rd("14_kernel", "14_kernel_summary.csv")
k24 <- rd("24_visium_cell_matched", "24_visium_cell_matched_summary.csv")
k16 <- rd("16_stereoseq", "16_mechanism_summary.csv")
k14$dataset <- c(AD = "AD cortex (Visium)", demo = "stMLnet tutorial data (Visium)")[k14$dataset]
k14$receivers <- "all receiving spots, pooled across sections"
k24$dataset <- "AD cortex (Visium)";      k24$receivers <- "receptor-positive receiving spots, per section"
k16$dataset <- "Prefrontal cortex (Stereo-seq)"; k16$receivers <- "receptor-positive receiving cells, per section"
cols <- c("dataset", "receivers", "kernel", "metric", "n", "median", "q25", "q75", "frac_gt_0.95")
t9 <- rbind(k14[, cols], k24[, cols], k16[, cols])
v <- function(d, k, m) d$median[d$kernel == k & d$metric == m]
check(round(v(k14[k14$dataset == "AD cortex (Visium)", ], "stMLnet_1/d", "rho_real_vs_swap_ligand"), 3) == 0.996, "AD cortex, 1/d kernel: median rho with ligand-swapped decoys 0.996")
check(round(v(k24, "stMLnet_1/d", "rho_activity_real_vs_swap_ligand"), 2) == 0.85, "AD cortex, receptor-positive spots: 0.85")
check(round(v(k16, "stMLnet_1/d", "rho_activity_real_vs_swap_ligand"), 2) == 0.61, "Stereo-seq, receptor-positive cells: 0.61")
add_table("S9", "Ligand identity in the activity score under stMLnet's kernel and the diffusion kernel",
          "kernel: stMLnet_1/d (untruncated reciprocal distance) or diffusion_K0 (K0(d/100 um), truncated at 600 um). Metrics are Spearman correlations (rho) between the real pair and its decoys of the stated type, between activity and receptor expression, or the coefficient of variation (cv) of the ligand supply; rho_supply_*: the same correlation for the ligand-supply term alone. n: decoy comparisons or edges; median, q25, q75: quartiles; frac_gt_0.95: fraction of values above 0.95.",
          t9, "results/14_kernel/14_kernel_summary.csv; results/24_visium_cell_matched/24_visium_cell_matched_summary.csv; results/16_stereoseq/16_mechanism_summary.csv")

# ---- Table S10: kernel range ----------------------------------------------------------
kr <- rd("22_kernel_range", "22_kernel_range_summary.csv")
kr$dataset <- c(AD = "AD cortex (Visium)", demo = "stMLnet tutorial data (Visium)")[kr$dataset]
z <- kr[kr$dataset == "AD cortex (Visium)" & kr$metric == "zero_supply_fraction", ]
check(round(z$median[z$kernel == "K0_100"], 2) == 0.53 && round(z$median[z$kernel == "K0_50"], 2) == 0.81, "AD cortex: 53% of receiving spots without ligand at lambda = 100 um, 81% at 50 um")
add_table("S10", "Sensitivity of the mechanism metrics to the form and range of the kernel",
          "kernel: stMLnet_1/d (untruncated), 1/d_600 (reciprocal weight truncated at 600 um), K0_50 to K0_500 (K0(d/lambda) with lambda in um, truncated at 6 lambda). zero_supply_fraction: fraction of receiving spots whose ligand supply is zero. Other metrics as in Table S9.",
          kr, "results/22_kernel_range/22_kernel_range_summary.csv")

# ---- Table S11: replacement audit, model fit --------------------------------------------
r21 <- rd("21_visium_diffusion", "21_replacement_summary.csv")
r12 <- rd("12_demo_audit", "12_model_r2_by_decoy_type.csv")
r16 <- rd("16_stereoseq", "16_replacement_summary.csv")
h <- c("dataset", "kernel", "decoy_type", "n_targets", "delta_r2_median", "frac_targets_real_higher", "n_cell_type_pairs", "pairs_real_higher", "sign_test_p")
a1 <- data.frame("AD cortex (Visium)", ifelse(r21$kernel == "diffusion", "diffusion_K0", r21$kernel), r21$decoy_type, r21$n_models, r21$delta_median, r21$frac_real_higher, r21$n_cp, r21$cp_real_higher, r21$sign_p, stringsAsFactors = FALSE)
a2 <- data.frame("stMLnet tutorial data (Visium)", "stMLnet_1/d", r12$type, r12$n_models, r12$delta_median, r12$frac_real_higher, r12$n_cp, r12$cp_real_higher, r12$sign_p, stringsAsFactors = FALSE)
a3 <- data.frame("Prefrontal cortex (Stereo-seq)", r16$kernel, r16$decoy_type, r16$n_models, r16$delta_r2_median, r16$frac_models_real_higher, r16$n_cp, r16$cp_real_higher, r16$sign_p, stringsAsFactors = FALSE)
names(a1) <- names(a2) <- names(a3) <- h
t11 <- rbind(a1, a2, a3)
t11$targets <- "all targets"
fs <- rd("29_call_level", "29b_forest_sensitivity.csv")
fs <- fs[fs$targets != "all targets", ]
fs$kernel <- "stMLnet_1/d"
t11 <- rbind(t11, fs[, names(t11)])
check(identical(a1$pairs_real_higher[a1$kernel == "stMLnet_1/d"], c(14L, 18L, 10L)), "AD cortex, 1/d kernel: real forest better in 14, 18 and 10 of 26 cell-type pairs")
check(identical(a2$pairs_real_higher, c(7L, 7L, 11L)), "tutorial data: 7, 7 and 11 of 17 cell-type pairs")
add_table("S11", "Replacement audit: model fit of the real forests against the decoy forests",
          "delta_r2_median: median over targets of the out-of-bag R2 of the real forest minus the mean R2 of the two replacement forests of the stated decoy type. pairs_real_higher: cell-type pairs whose median difference is positive; sign_test_p: two-sided sign test over cell-type pairs. targets: all targets, or the sensitivity analyses restricted to targets whose seven forests were all fitted with the same number of features, or to targets that are not themselves a ligand or receptor among the features.",
          t11, "results/21_visium_diffusion/21_replacement_summary.csv; results/12_demo_audit/12_model_r2_by_decoy_type.csv; results/16_stereoseq/16_replacement_summary.csv; results/29_call_level/29b_forest_sensitivity.csv")

# ---- Table S12: composition and depth baselines -------------------------------------------
cmp <- rd("21_visium_diffusion", "21_composition_summary.csv")
names(cmp) <- c("comparison", "n_targets", "delta_r2_median", "frac_targets_first_higher", "n_cell_type_pairs", "pairs_first_higher", "sign_test_p")
check(cmp$pairs_first_higher[1] == 24, "composition alone better than the real pairs in 24 of 26 cell-type pairs")
add_table("S12", "What the forests fit: composition baselines in the AD cortex",
          "comparison: first model minus second model. composition: forests given the seven RCTD weights of the receiving spot; real, swapL and matched: activities of the real pairs, of their first ligand-swapped decoys or of their first expression-matched decoys; 1/d and K0: kernel.",
          cmp, "results/21_visium_diffusion/21_composition_summary.csv")

# ---- Table S13: spike-in power of the replacement audit --------------------------------------
pw <- rd("13_power", "13_power_summary.csv")
pw$dataset <- c(AD = "AD cortex (Visium)", demo = "stMLnet tutorial data (Visium)")[pw$dataset]
x <- pw[pw$dataset == "AD cortex (Visium)" & pw$r_inj == 0.1, ]
check(all(x$cp_real_higher == 23) && all(x$n_cp == 26), "AD cortex, 10% injected: 23 of 26 cell-type pairs for all three decoy types")
names(pw) <- c("dataset", "injected_variance_fraction", "decoy_type", "n_targets", "n_cell_type_pairs", "r2_real_median", "delta_r2_median",
               "frac_targets_real_higher", "pairs_real_higher", "sign_test_p", "frac_targets_injected_pair_more_important")
add_table("S13", "Spike-in power of the replacement audit",
          "injected_variance_fraction: fraction r of target variance carried by the injected pair-specific term. frac_targets_injected_pair_more_important: fraction of targets in which the importance of the injected real pair exceeded that of the decoys in its position. Other columns as in Table S11.",
          pw, "results/13_power/13_power_summary.csv")

# ---- Table S14: decoy-calibrated inference ------------------------------------------------------
units <- c(all = "all 37 sections", Control = "control", earlyAD = "early AD", AD = "late-stage AD", AD_DS = "DSAD")
inf <- do.call(rbind, lapply(names(units), function(u) {
  d <- rd("09_decoy_knockoff", paste0("09c_edges_", u, ".csv"))
  d$sections <- units[u]
  d[!is.na(d$real), ]
}))
first <- tapply(inf$kappa == 0, inf$sections, sum)[units]
sel   <- tapply(inf$selected, inf$sections, sum)[units]
check(identical(as.integer(first), c(2L, 6L, 1L, 3L, 1L)), "real pair ranks first for 2, 6, 1, 3 and 1 edges (pooled, control, early AD, late-stage AD, DSAD)")
check(sum(sel) == 0 && sum(inf$selected_second) == 0, "no edge selected in any unit, under either gap statistic")
check(identical(as.integer(tapply(inf$incl_kappa == 0, inf$sections, sum)[units]), c(5L, 8L, 4L, 4L, 4L)) && sum(inf$incl_selected) == 2,
      "with the predictor genes among the responses: real pair first for 5, 8, 4, 4 and 4 edges and CDH3-CDH3 selected in two units")
check(sum(inf$sections == "early AD") == 174, "174 edges scored in early AD")
det <- rd("19_supp_figures", "figS5_detection_data.csv")
inf$det_ligand <- det$det_ligand[match(inf$edge, det$edge)]
inf$det_receptor <- det$det_receptor[match(inf$edge, det$edge)]
check(!anyNA(inf$det_ligand) && !anyNA(inf$det_receptor), "Visium detection rates found for every edge")
fl <- rd("29_call_level", "29_knockoff_detection_floor.csv")
check(all(fl$n_selected == 0), "no edge selected with a detection floor of 0, 1%, 2% or 5%")
t14 <- data.frame(sections = inf$sections, edge = inf$edge, sender = inf$sender, ligand = inf$ligand, receptor = inf$receptor, receiver = inf$receiver,
                  class = inf$class, n_targets_scored = inf$n_tg, score_real = inf$real, score_decoy_median = inf$decoy_median,
                  score_decoy_max = inf$decoy_max, n_decoys_scored = inf$n_decoy_scored, p_empirical = inf$p_emp, real_ranks_first = inf$kappa == 0, tau = inf$tau,
                  selected_q_0.1 = inf$selected, visium_detection_ligand = inf$det_ligand, visium_detection_receptor = inf$det_receptor,
                  ligand_or_receptor_among_own_targets = inf$real_gene_in_targets, score_real_without_exclusion = inf$incl_real,
                  p_empirical_without_exclusion = inf$incl_p_emp, selected_without_exclusion = inf$incl_selected, stringsAsFactors = FALSE)
add_table("S14", "Decoy-calibrated inference with a diffusion kernel: every edge in the pooled sections and in each diagnostic group",
          "score: mean squared t statistic of the supply-by-receptor interaction over the edge's downstream targets, for the real pair and for its 40 decoys; genes that are a ligand or receptor of any of the 41 candidate pairs were removed from the targets. n_decoys_scored: decoys with a score (a decoy whose predictors are collinear has none). p_empirical: (1 + decoys scoring at least the real pair)/(1 + n_decoys_scored). tau: highest score minus the median of the 41 scores. selected_q_0.1: selected by the filter at nominal q = 0.1. visium_detection_*: fraction of the 108,322 spots of the 37 sections in which the ligand or receptor is detected. *_without_exclusion: the same quantities with the predictor genes kept among the targets.",
          t14, "results/09_decoy_knockoff/09c_edges_all.csv, 09c_edges_Control.csv, 09c_edges_earlyAD.csv, 09c_edges_AD.csv, 09c_edges_AD_DS.csv; results/19_supp_figures/figS5_detection_data.csv")

# ---- Table S15: power of the decoy-calibrated inference ----------------------------------------------
kp <- rd("25_knockoff_power", "25_knockoff_power_summary.csv")
mx <- rd("25_knockoff_power", "25_knockoff_power_mixture.csv")
check(nrow(kp) == 7 && nrow(mx) == 18, "power: 7 settings with signal on every edge or none, 18 with signal on a fraction of the edges")
t15 <- rbind(
  data.frame(expected_t = kp$t0, fraction_of_targets = kp$frac, fraction_of_edges_with_signal = ifelse(kp$t0 == 0, 0, 1), n_draws = kp$n_draws,
             frac_edges_real_first = kp$rank_first, frac_edges_real_first_min = kp$rank_first_min, frac_edges_real_first_max = kp$rank_first_max,
             frac_edges_p_at_most_0.05 = kp$frac_p_at_most_0.05, n_selected = kp$n_selected, n_selected_min = kp$n_selected_min, n_selected_max = kp$n_selected_max,
             frac_carriers_selected = ifelse(kp$t0 == 0, NA, kp$frac_selected), false_discovery_proportion = NA_real_),
  data.frame(expected_t = mx$t0, fraction_of_targets = mx$frac, fraction_of_edges_with_signal = mx$frac_edges_with_signal, n_draws = mx$n_draws,
             frac_edges_real_first = NA_real_, frac_edges_real_first_min = NA_real_, frac_edges_real_first_max = NA_real_, frac_edges_p_at_most_0.05 = NA_real_,
             n_selected = mx$n_selected_mean, n_selected_min = NA_real_, n_selected_max = NA_real_, frac_carriers_selected = mx$frac_carriers_selected,
             false_discovery_proportion = mx$fdp_mean))
add_table("S15", "Detection and false discoveries of the decoy-calibrated inference under signal injection",
          "expected_t: expected t statistic of the injected supply-by-receptor signal on the spiked targets (0: no injection); fraction_of_targets: fraction of each edge's targets that were spiked; fraction_of_edges_with_signal: fraction of the 180 edges that carried signal, the others keeping their observed scores; n_draws: random draws of the spiked targets (and of the carrier edges). Values are means over draws, with the range where given. frac_carriers_selected: fraction of the edges with signal selected at q = 0.1; false_discovery_proportion: mean fraction of selected edges without injected signal.",
          t15, "results/25_knockoff_power/25_knockoff_power_summary.csv, 25_knockoff_power_mixture.csv")

# ---- Tables S16-S17: CellChat v2 and COMMOT -----------------------------------------------------------
AD_LAB <- "AD cortex (37 Visium sections)"; TU_LAB <- "Breast cancer tutorial (1 Visium section)"
cs <- rd("17_cellchat", "17_cellchat_summary.csv"); cs <- cbind(dataset = AD_LAB, method = "CellChat v2 (spatial mode)", cs, stringsAsFactors = FALSE)
ms <- rd("23_commot", "23_commot_summary.csv");     ms <- cbind(dataset = AD_LAB, method = "COMMOT", ms, stringsAsFactors = FALSE)
ct <- rd("28_tutorial_ccc", "28_cellchat_summary.csv"); ct <- cbind(dataset = TU_LAB, method = "CellChat v2 (spatial mode)", ct, stringsAsFactors = FALSE)
mt <- rd("28_tutorial_ccc", "28_commot_summary.csv");   mt <- cbind(dataset = TU_LAB, method = "COMMOT", mt, stringsAsFactors = FALSE)
t16 <- rbind(cs, ms, ct, mt)
check(round(cs$sig_rate_real[1], 3) == 0.144 && round(ms$sig_rate_real[1], 3) == 0.050, "significant calls for real pairs: 14.4% (CellChat v2) and 5.0% (COMMOT)")
names(t16) <- c("dataset", "method", "decoy_type", "n_edges", "win_rate_mean", "n_cell_type_pairs", "pairs_real_higher", "pairs_decoy_higher", "pairs_tied",
                "sign_test_p", "call_rate_real", "call_rate_decoy")
add_table("S16", "CellChat v2 and COMMOT: real pairs against each decoy type in the AD cortex and in the breast cancer tutorial section",
          "win_rate_mean: mean over edges of the fraction of decoys whose mean communication probability (CellChat v2) or score (COMMOT) was exceeded by the real pair's, ties counted as half. call_rate_decoy: fraction of section-by-pair tests of the stated decoy type called significant; call_rate_real: the same fraction for all real pairs (180 edges in the cortex; rates on the edges that have the stated decoys are in Table S18). pairs_*: cell-type pairs whose median win rate minus 0.5 is above, below or equal to zero; sign_test_p: two-sided sign test over cell-type pairs.",
          t16, "results/17_cellchat/17_cellchat_summary.csv; results/23_commot/23_commot_summary.csv; results/28_tutorial_ccc/28_cellchat_summary.csv, 28_commot_summary.csv")
ce <- rd("17_cellchat", "17_cellchat_per_edge.csv"); ce <- cbind(dataset = AD_LAB, method = "CellChat v2 (spatial mode)", ce, stringsAsFactors = FALSE)
me <- rd("23_commot", "23_commot_per_edge.csv");     me <- cbind(dataset = AD_LAB, method = "COMMOT", me, stringsAsFactors = FALSE)
for (d in list(ce, me)) {
  check(sum(d$sig_real > d$sig_decoy) %in% c(61, 65) && sum(d$sig_real < d$sig_decoy) %in% c(91, 95),
        paste0(d$method[1], ": edges in which the real pair is called more / less often than its decoys = ",
               sum(d$sig_real > d$sig_decoy), " / ", sum(d$sig_real < d$sig_decoy)))
}
te <- rbind(cbind(dataset = TU_LAB, method = "CellChat v2 (spatial mode)", rd("28_tutorial_ccc", "28_cellchat_per_edge.csv"), stringsAsFactors = FALSE),
            cbind(dataset = TU_LAB, method = "COMMOT", rd("28_tutorial_ccc", "28_commot_per_edge.csv"), stringsAsFactors = FALSE))
te$win_homophilic <- NA_real_
check(nrow(te) == 2 * 761, "tutorial: 761 edges for each method")
t17 <- rbind(ce, me, te[, names(ce)])
names(t17) <- c("dataset", "method", "edge", "cell_type_pair", "mean_score_real", "n_decoys", "call_rate_real", "call_rate_decoys",
                "win_vs_swap_ligand", "win_vs_swap_receptor", "win_vs_matched", "win_vs_homophilic")
add_table("S17", "CellChat v2 and COMMOT: every edge in the AD cortex and in the breast cancer tutorial section",
          "mean_score_real: mean communication probability (CellChat v2) or score (COMMOT) of the real pair across sections (37 in the AD cortex, one in the tutorial). call_rate_real: fraction of sections in which the real pair is called significant; call_rate_decoys: mean of that fraction over its decoys. win_vs_*: fraction of decoys of the stated type whose mean score the real pair exceeds (ties 0.5).",
          t17, "results/17_cellchat/17_cellchat_per_edge.csv; results/23_commot/23_commot_per_edge.csv; results/28_tutorial_ccc/28_cellchat_per_edge.csv, 28_commot_per_edge.csv")

# ---- Tables S18-S21: call-level summaries and gene specificity --------------------------------------------------------------------
t18 <- rd("29_call_level", "29_call_tests.csv")
t18a <- t18[t18$decoys == "all decoys", ]
check(nrow(t18a) == 4 && identical(as.integer(t18a$edges_real_more[t18a$dataset == "AD cortex"]), c(61L, 65L)),
      "call tests: four method-dataset rows against all decoys; AD edge counts 61 and 65")
add_table("S18", "Significance calls of CellChat v2 and COMMOT: real pairs against their decoys, with edges and with cell-type pairs as units",
          "decoys: the decoys against which the real pair is compared (all, or one type). call_rate_*: fraction of section-by-pair tests called significant (p < 0.05 and score > 0), by pair type, over all edges. matched_rate_*: the same fractions on the edges that have decoys of the stated type. rate_difference: mean over these edges of the real pair's call rate minus that of its decoys; diff_ci_edges_* and diff_ci_pairs_*: 95% percentile bootstrap intervals from 10,000 resamples of edges or of whole cell-type pairs. donors_*: donors in which the matched rate of real pairs was above, below or equal to that of the decoys (all donors share the same pairs). edges_*: edges whose real pair is called in more, fewer or the same fraction of sections as its decoys on average; edge_sign_p: two-sided sign test over edges (edges share genes and sections, so this count is descriptive). cp_*: cell-type pairs whose mean edge difference is above, below or equal to zero; cp_sign_p: two-sided sign test over cell-type pairs.",
          t18, "results/29_call_level/29_call_tests.csv")
t19 <- rd("29_call_level", "29_topk_summary.csv")
nh <- rd("29_call_level", "29_topk_ad_without_homophilic.csv")
t19 <- rbind(t19[, c("dataset", "method", "scope", "k", "n_sections", "share_real", "expected_share", "n_cell_type_pairs_top", "sections_below_expected", "sections_above_expected", "n_real_total", "n_real_expected", "n_distinct_tests", "p_label_exchange")],
             data.frame(dataset = nh$dataset, method = nh$method, scope = nh$scope, k = nh$k, n_sections = NA_integer_, share_real = nh$share_real,
                        expected_share = nh$expected_share, n_cell_type_pairs_top = NA_real_, sections_below_expected = NA_integer_, sections_above_expected = NA_integer_,
                        n_real_total = NA_integer_, n_real_expected = NA_real_, n_distinct_tests = NA_integer_, p_label_exchange = NA_real_))
add_table("S19", "Share of documented pairs among the top-ranked tests of CellChat v2 and COMMOT",
          "Within each section, all tests with a positive score (or only the significant ones) were ranked by communication probability (CellChat v2) or score (COMMOT), and the share of real pairs among the k highest was recorded (ties at the k-th score included). share_real and expected_share (the share of real pairs among all tests of the section) are means over sections; n_cell_type_pairs_top: number of sender-receiver cell-type pairs among the top-ranked tests (mean over sections). sections_below/above_expected: sections in which the share was below or above expectation. n_real_total and n_real_expected: real pairs among all top-ranked entries and one seventh of the entries; n_distinct_tests: distinct candidate pairs (edge and candidate) among the entries. p_label_exchange: two-sided p value from the exact distribution of n_real_total when one of the seven candidates of every edge is designated real at random, the same in all sections.",
          t19, "results/29_call_level/29_topk_summary.csv; results/29_call_level/29_topk_ad_without_homophilic.csv")

t20 <- rd("29_call_level", "29_topk_pair_types.csv")
add_table("S20", "Pair types among the top-ranked tests of CellChat v2 and COMMOT",
          "share_of_top: fraction of the k highest-scoring tests of each section (pooled over sections; ties at the k-th score included) that are real pairs or decoys of each type; share_of_all_tests: the same fraction among all tests.",
          t20, "results/29_call_level/29_topk_pair_types.csv")

t21 <- rd("28_tutorial_ccc", "28_gene_specificity_summary.csv")
check(nrow(t21) == 4 && setequal(t21$dtype, c("real", "swap_receptor", "swap_ligand", "matched")), "gene specificity: four pair types")
add_table("S21", "Expression level and group specificity of the genes of real pairs and decoys in the breast cancer tutorial section",
          "Medians over the pairs of each type (761 real pairs and their decoys). level: mean normalised expression of the ligand over the spots of the sending group, or of the receptor over the spots of the receiving group. specificity: that mean divided by the gene's mean over all spots of the section.",
          t21, "results/28_tutorial_ccc/28_gene_specificity_summary.csv (per pair: 28_gene_specificity_per_pair.csv)")

check(length(TAB) == 21 && identical(names(TAB), paste0("S", 1:21)), "21 tables, S1 to S21")

# ---- Write csv files ----------------------------------------------------------------------------------
slug <- c("visium_sections", "network_size", "edges", "decoys_audit", "decoys_tutorial", "decoys_inference", "stereoseq_sections",
          "software", "kernel_metrics", "kernel_range", "replacement_fit", "composition_baselines", "spikein_power",
          "inference_edges", "inference_power", "cellchat_commot_summary", "cellchat_commot_edges", "call_tests", "top_ranked", "top_ranked_pair_types", "tutorial_gene_specificity")
old <- c(list.files(OUT_DIR, pattern = "^Table_S[0-9]+_.*\\.csv$", full.names = TRUE),
         setdiff(list.files(OUT_DIR, pattern = "^Additional_file_2_Tables_.*\\.xlsx$", full.names = TRUE), XLSX_FILE))
if (length(old) > 0) {
  file.remove(old)
}
csv_name <- sprintf("Table_S%02d_%s.csv", 1:21, slug)
for (i in 1:21) {
  write.csv(TAB[[i]]$data, file.path(OUT_DIR, csv_name[i]), row.names = FALSE, na = "")
}

# ---- Write the workbook ---------------------------------------------------------------------------------
# One sheet per table with the column names in row 1; titles and column definitions are on the first sheet.
cont <- data.frame(Table = paste0("Table ", names(TAB)), Sheet = names(TAB), Title = vapply(TAB, function(x) x$title, ""),
                   Rows = vapply(TAB, function(x) nrow(x$data), 0L), Notes = vapply(TAB, function(x) x$note, ""),
                   stringsAsFactors = FALSE)
sheets <- c(list(Contents = cont), lapply(TAB, function(x) x$data))
writexl::write_xlsx(sheets, XLSX_FILE, col_names = TRUE, format_headers = TRUE)

# ---- Table map ---------------------------------------------------------------------------------------------
tm <- data.frame(table = paste0("Table ", names(TAB)), title = vapply(TAB, function(x) x$title, ""),
                 csv = file.path("tables", csv_name), rows = vapply(TAB, function(x) nrow(x$data), 0L),
                 source = vapply(TAB, function(x) x$source, ""), stringsAsFactors = FALSE)
write.csv(tm, MAP_FILE, row.names = FALSE)
log_msg("Written: ", XLSX_FILE)
log_msg("Written: ", MAP_FILE)
log_msg("Done.")
close(LOG_CON)
