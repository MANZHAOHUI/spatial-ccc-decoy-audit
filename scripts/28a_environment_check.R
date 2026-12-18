# =============================================================================
# 28a_environment_check.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: check that the environment used for script 28 reproduces the CellChat v2 and COMMOT results of scripts 17 and 23, which were
#   run on another computer. One AD cortex section (Oct_2021_2) is analysed again:
#   (1) CellChat v2 with all 1,260 pairs (180 real pairs and their 1,080 decoys) and the settings of script 17; the communication
#       probabilities and permutation p values are compared with the section's result saved by script 17;
#   (2) COMMOT with the unchanged worker of script 23 on 12 randomly drawn edges (their real pairs and decoys); scores, p values and the
#       mechanism metrics are compared with the table written by script 23.
# Input: DATA_DIR/derived/23_commot/input/ (per-section export of script 23); DATA_DIR/derived/17_cellchat/17_Oct_2021_2.rds (script 17);
#   DATA_DIR/reference/priors/CellChatDB.human.rda (script 06); PROJ_DIR/results/09_decoy_knockoff/26_decoys_audit_AD.csv (script 26),
#   09b_edges_all.csv (script 09b); PROJ_DIR/results/23_commot/23_commot_per_section_pair.csv (script 23).
# Output: PROJ_DIR/results/28_tutorial_ccc/28a_environment_check.csv; log.
# Environment: as script 28. Run time about 5 minutes. Run the whole script with the Source button.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")
OUT_DIR  <- file.path(PROJ_DIR, "results", "28_tutorial_ccc")
EXP_DIR  <- file.path(DATA_DIR, "derived", "23_commot", "input")
CC_FILE  <- file.path(DATA_DIR, "derived", "17_cellchat", "17_Oct_2021_2.rds")
CCDB_FILE <- file.path(DATA_DIR, "reference", "priors", "CellChatDB.human.rda")
CCDB_MD5  <- "0f6fc169c66a9c9da14cc64c54274a23"
WORKER23 <- file.path(PROJ_DIR, "scripts", "23_commot_worker.py")
PY       <- Sys.getenv("ADSTML_PYTHON", unset = file.path(DATA_DIR, "py_commot", "Scripts", "python.exe"))   # venv created by script 23 (Windows)
WORK_DIR <- file.path(DATA_DIR, "derived", "28_tutorial", "env_check")
SECTION  <- "Oct_2021_2"
N_EDGES_COMMOT <- 12
SEED     <- 7
TOL      <- 1e-12   # largest absolute difference accepted as identical (floating-point rounding)

for (d in c(LOG_DIR, OUT_DIR, WORK_DIR)) {
  if (!dir.exists(d)) {
    dir.create(d, recursive = TRUE)
  }
  if (!dir.exists(d)) {
    stop("Could not create directory; check that the path is writable: ", d)
  }
}
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "28a_environment_check_%Y%m%d_%H%M%S.log"))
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
log_msg("Log file: ", LOG_FILE)
log_msg("R version: ", R.version.string, "; platform: ", R.version$platform)
for (f in c(file.path(EXP_DIR, SECTION, c("counts.mtx", "genes.txt", "spots.csv")), file.path(EXP_DIR, c("edge_sets.csv", "pairs_unique.csv")),
            CC_FILE, CCDB_FILE, WORKER23, PY)) {
  if (!file.exists(f)) {
    close(LOG_CON)
    stop("Input not found: ", f, " (run scripts 06, 17, 23 and 26 first)")
  }
}
suppressPackageStartupMessages({
  library(Matrix)
  library(CellChat)
})
log_msg("  CellChat ", as.character(packageVersion("CellChat")), "; Matrix ", as.character(packageVersion("Matrix")))
check(as.character(packageVersion("CellChat")) == "2.2.0.9001", "CellChat version 2.2.0.9001")
check(unname(tools::md5sum(CCDB_FILE)) == CCDB_MD5, "CellChatDB.human.rda matches the checksum of script 06")

# =============================================================================
# (1) CellChat v2, settings and database of script 17
# =============================================================================
log_msg("==== (1) CellChat v2 on ", SECTION, " ====")
au <- read.csv(file.path(PROJ_DIR, "results", "09_decoy_knockoff", "26_decoys_audit_AD.csv"), stringsAsFactors = FALSE)
E <- read.csv(file.path(PROJ_DIR, "results", "09_decoy_knockoff", "09b_edges_all.csv"), stringsAsFactors = FALSE)
eord <- unique(au$edge)                         # edge order of scripts 09 and 17
E <- E[match(eord, E$edge), ]
check(identical(E$edge, eord) && nrow(E) == 180, "180 edges in the order of script 17")
ANNOT <- c(secreted = "Secreted Signaling", ecm = "ECM-Receptor", contact = "Cell-Cell Contact")
ft <- do.call(rbind, lapply(seq_len(nrow(E)), function(i) {
  d <- au[au$edge == E$edge[i], ]
  d <- d[order(d$decoy_index), ]
  pr <- rbind(data.frame(lig = E$ligand[i], rec = E$receptor[i], dtype = "real"),
              data.frame(lig = d$decoy_ligand, rec = d$decoy_receptor, dtype = d$decoy_type))
  pr$edge <- E$edge[i]
  pr$set <- seq_len(nrow(pr)) - 1L
  pr$sender <- E$sender[i]
  pr$receiver <- E$receiver[i]
  pr$annotation <- ANNOT[E$class[i]]
  pr
}))
ft$interaction_name <- paste0(ft$lig, "_", ft$rec, "__", gsub("[|]", ".", ft$edge), "__set", ft$set)
check(nrow(ft) == 1260 && !anyDuplicated(ft$interaction_name), "1,260 uniquely named pairs")
env <- new.env()
load(CCDB_FILE, envir = env)
db0 <- env$CellChatDB.human
rm(env)
not_official <- setdiff(unique(c(ft$lig, ft$rec)), db0$geneInfo$Symbol)
geneInfo <- as.data.frame(db0$geneInfo)
if (length(not_official)) {
  add <- geneInfo[rep(1, length(not_official)), ]
  add[] <- NA
  add$Symbol <- not_official
  geneInfo <- rbind(geneInfo, add)
}
inter <- data.frame(interaction_name = ft$interaction_name, pathway_name = paste0("AUDIT_", ft$dtype), ligand = ft$lig, receptor = ft$rec,
                    agonist = "", antagonist = "", co_A_receptor = "", co_I_receptor = "", annotation = ft$annotation,
                    interaction_name_2 = paste(ft$lig, "-", ft$rec), evidence = "this study", is_neurotransmitter = FALSE,
                    version = "audit", stringsAsFactors = FALSE)
rownames(inter) <- inter$interaction_name
DB <- list(interaction = inter, complex = db0$complex, cofactor = db0$cofactor, geneInfo = geneInfo)
# Expression of the section from the export of script 23: raw counts of the same genes and each spot's total over all genes, normalised
# exactly as in script 17 (counts per 10,000 of the all-gene total, log1p).
cnt <- as(Matrix::readMM(file.path(EXP_DIR, SECTION, "counts.mtx")), "CsparseMatrix")
genes <- readLines(file.path(EXP_DIR, SECTION, "genes.txt"))
sp <- read.csv(file.path(EXP_DIR, SECTION, "spots.csv"), stringsAsFactors = FALSE)
dimnames(cnt) <- list(genes, sp$barcode)
check(setequal(genes, unique(c(ft$lig, ft$rec))), "the export holds exactly the genes of the 1,260 pairs")
X <- cnt %*% Diagonal(x = 1e4 / sp$nUMI)
X@x <- log1p(X@x)
colnames(X) <- sp$barcode
meta <- data.frame(labels = sp$niche, samples = SECTION, row.names = sp$barcode)
coords <- data.frame(x = sp$x_um, y = sp$y_um, row.names = sp$barcode)
future::plan("sequential")
t0 <- Sys.time()
cc <- suppressWarnings(createCellChat(object = X, meta = meta, group.by = "labels", datatype = "spatial", coordinates = coords,
                                      spatial.factors = data.frame(ratio = 1, tol = 65 / 2)))
cc@DB <- DB
cc <- subsetData(cc)
cc <- identifyOverExpressedGenes(cc)
cc <- identifyOverExpressedInteractions(cc, features = rownames(cc@data.signaling))
cc <- computeCommunProb(cc, type = "truncatedMean", trim = 0.1, distance.use = TRUE, interaction.range = 250,
                        scale.distance = 0.01, contact.dependent = TRUE, contact.range = 100, nboot = 100)
cc <- filterCommunication(cc, min.cells = 10)
pr <- cc@net$prob
pv <- cc@net$pval
grp <- dimnames(pr)[[1]]
keep <- ft$interaction_name %in% dimnames(pr)[[3]] & ft$sender %in% grp & ft$receiver %in% grp
idx <- ft[keep, ]
new <- data.frame(interaction_name = idx$interaction_name,
                  prob = pr[cbind(match(idx$sender, grp), match(idx$receiver, grp), match(idx$interaction_name, dimnames(pr)[[3]]))],
                  pval = pv[cbind(match(idx$sender, grp), match(idx$receiver, grp), match(idx$interaction_name, dimnames(pv)[[3]]))])
old <- readRDS(CC_FILE)
mm <- merge(new, old$net, by = "interaction_name", suffixes = c("_new", "_old"))
log_msg("CellChat: ", nrow(new), " pairs now, ", nrow(old$net), " in script 17, ", nrow(mm), " matched; ",
        round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " minutes")
cc_prob <- max(abs(mm$prob_new - mm$prob_old))
cc_p <- max(abs(mm$pval_new - mm$pval_old))
cc_call <- mean((mm$pval_new < 0.05 & mm$prob_new > 0) == (mm$pval_old < 0.05 & mm$prob_old > 0))
log_msg("CellChat: largest difference in probability ", signif(cc_prob, 3), "; in p value ", signif(cc_p, 3), "; significance calls agreeing ", cc_call)
check(nrow(mm) == 1260 && cc_prob < TOL && cc_p < TOL, "CellChat reproduces script 17 for all 1,260 pairs")

# =============================================================================
# (2) COMMOT, unchanged worker of script 23
# =============================================================================
log_msg("==== (2) COMMOT on ", SECTION, " ====")
es <- read.csv(file.path(EXP_DIR, "edge_sets.csv"), stringsAsFactors = FALSE)
pu <- read.csv(file.path(EXP_DIR, "pairs_unique.csv"), stringsAsFactors = FALSE)
set.seed(SEED)
pick <- sample(unique(es$edge), N_EDGES_COMMOT)
es_s <- es[es$edge %in% pick, ]
pu_s <- pu[pu$pair_id %in% es_s$pair_id, ]
in_dir <- file.path(WORK_DIR, "in")
out_dir <- file.path(WORK_DIR, "out")
unlink(c(in_dir, out_dir), recursive = TRUE)
dir.create(file.path(in_dir, SECTION), recursive = TRUE)
dir.create(out_dir)
file.copy(file.path(EXP_DIR, SECTION, c("counts.mtx", "genes.txt", "spots.csv")), file.path(in_dir, SECTION))
write.csv(es_s, file.path(in_dir, "edge_sets.csv"), row.names = FALSE)
write.csv(pu_s, file.path(in_dir, "pairs_unique.csv"), row.names = FALSE)
write.csv(data.frame(section = SECTION), file.path(in_dir, "sections.csv"), row.names = FALSE)
py_log <- file.path(LOG_DIR, sub("\\.log$", "_python.log", basename(LOG_FILE)))
t0 <- Sys.time()
st <- system2(PY, c(shQuote(WORKER23), "--in_dir", shQuote(in_dir), "--out_dir", shQuote(out_dir), "--log", shQuote(py_log),
                    "--workers", 1, "--dis_thr", 250, "--nperm", 100, "--seed", 1, "--n_check", 2, "--settings", "env_check"))
check(identical(as.integer(st), 0L), "COMMOT worker of script 23 finished without error")
nw <- read.csv(file.path(out_dir, paste0(SECTION, ".csv")), stringsAsFactors = FALSE)
od <- read.csv(file.path(PROJ_DIR, "results", "23_commot", "23_commot_per_section_pair.csv"), stringsAsFactors = FALSE)
od <- od[od$section == SECTION & od$edge %in% pick, ]
m2 <- merge(nw, od, by = c("section", "edge", "set"), suffixes = c("_new", "_old"))
log_msg("COMMOT: ", nrow(pu_s), " gene pairs of ", N_EDGES_COMMOT, " edges; ", nrow(m2), " rows matched; ",
        round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " minutes")
cm <- sapply(c("score", "pval", "rho_vs_real", "rho_receptor", "n_recv_signal"), function(v) {
  a <- m2[[paste0(v, "_new")]]
  b <- m2[[paste0(v, "_old")]]
  if (!identical(is.na(a), is.na(b))) return(Inf)
  ok <- !is.na(a)
  if (!any(ok)) 0 else max(abs(a[ok] - b[ok]))
})
for (v in names(cm)) log_msg("COMMOT: largest difference in ", v, " ", signif(cm[v], 3))
check(nrow(m2) == 7 * N_EDGES_COMMOT && all(cm[c("score", "pval", "n_recv_signal")] < TOL) && all(cm[c("rho_vs_real", "rho_receptor")] < 1e-6),
      "COMMOT reproduces script 23 (scores, p values and received-signal counts to rounding; correlations to 1e-6)")

out <- data.frame(method = c("CellChat v2", rep("COMMOT", length(cm))), section = SECTION,
                  quantity = c("probability", names(cm)), n_compared = c(nrow(mm), rep(nrow(m2), length(cm))),
                  max_abs_difference = c(cc_prob, unname(cm)), stringsAsFactors = FALSE)
out <- rbind(out, data.frame(method = "CellChat v2", section = SECTION, quantity = "pval", n_compared = nrow(mm), max_abs_difference = cc_p))
write.csv(out, file.path(OUT_DIR, "28a_environment_check.csv"), row.names = FALSE)
log_msg("Written: ", file.path(OUT_DIR, "28a_environment_check.csv"))
log_msg("Done.")
close(LOG_CON)
