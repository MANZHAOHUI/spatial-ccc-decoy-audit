# =============================================================================
# 28_tutorial_cellchat_commot.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: a second tissue for the CellChat v2 and COMMOT audits. Both methods are run on the breast cancer Visium section distributed with
#   stMLnet's tutorial (Zenodo 10901775), with the authors' own cell-type labels, the authors' normalised expression and the real pairs and
#   decoys of script 12 (761 non-homophilic real ligand-receptor edges, 6 decoys each). Settings, database construction, summaries and tests are those of
#   scripts 17 (CellChat v2) and 23 (COMMOT), so that the two tissues are analysed identically.
# Design notes:
#   - Coordinates: the tutorial gives Visium array coordinates (sdimx = array row, sdimy = array column). They are converted to micrometres
#     with the Visium geometry (rows 100 x sin 60 = 86.6 um apart, columns 50 um apart), which places every spot 100 um from its six
#     neighbours; the conversion is checked below. CellChat then uses ratio = 1 and tol = 32.5 um, COMMOT dis_thr = 250 um, as in 17 and 23.
#   - Expression: the tutorial distributes normalised expression (no counts), which is used unchanged by both methods.
#   - CellChat annotation (contact-dependent or secreted): taken from CellChatDB v2 for real pairs listed there with the same ligand and
#     receptor gene, otherwise "Secreted Signaling"; decoys carry their real pair's annotation, as in script 17.
#   - Homophilic real pairs (6 of 767) are left out, because script 12 gave them swapped rather than self-pair decoys (see Part 1).
#   - COMMOT: single-pair runs with the functions of 23_commot_worker.py; 28_commot_worker_prenormalized.py only skips normalisation and
#     splits the one section across processes by edge.
# Input: DATA_DIR/external/stmlnet_demo/ex_inputs.rda (script 11); DATA_DIR/reference/priors/CellChatDB.human.rda (script 06);
#   PROJ_DIR/results/12_demo_audit/12_decoy_table.csv (script 12); the Python environment created by script 23.
# Output: DATA_DIR/derived/28_tutorial/ (exports and caches); result tables under PROJ_DIR/results/28_tutorial_ccc/ (including the expression
#   level and group specificity of the genes of every pair); logs (R and Python).
# Environment: R 4.4 or later with CellChat (commit 75253cd, installed by script 17); Python environment of script 23
#   (override with the environment variable ADSTML_PYTHON). Run time: CellChat about 10 minutes; COMMOT about 2-4 hours.
#   Run the whole script with the Source button.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")
OUT_DIR  <- file.path(PROJ_DIR, "results", "28_tutorial_ccc")
DERIVED_DIR <- file.path(DATA_DIR, "derived")
WORK_DIR <- file.path(DERIVED_DIR, "28_tutorial")
IN_DIR   <- file.path(WORK_DIR, "commot_input")
SEC_DIR  <- file.path(WORK_DIR, "commot_output")
WORKER   <- file.path(PROJ_DIR, "scripts", "28_commot_worker_prenormalized.py")
WORKER23 <- file.path(PROJ_DIR, "scripts", "23_commot_worker.py")
PY       <- Sys.getenv("ADSTML_PYTHON", unset = file.path(DATA_DIR, "py_commot", "Scripts", "python.exe"))   # venv created by script 23 (Windows)

DEMO_FILE  <- file.path(DATA_DIR, "external", "stmlnet_demo", "ex_inputs.rda")
DEMO_MD5   <- "c6244cbba23407b8fd3c897fc72479ac"   # checksum published on Zenodo record 10901775
CCDB_FILE  <- file.path(DATA_DIR, "reference", "priors", "CellChatDB.human.rda")
CCDB_MD5   <- "0f6fc169c66a9c9da14cc64c54274a23"
CELLCHAT_SHA <- "75253cd0c9e68410e6e721a6d3a0419a1d7e358f"
DECOY_TAB  <- file.path(PROJ_DIR, "results", "12_demo_audit", "12_decoy_table.csv")
SECTION    <- "stMLnet_tutorial"

ROW_UM <- 100 * sin(pi / 3)  # distance between Visium array rows (um)
COL_UM <- 50                 # distance between Visium array columns (um)
SPOT_SIZE <- 65; INTERACTION_RANGE <- 250; SCALE_DISTANCE <- 0.01; CONTACT_RANGE <- 100; NBOOT <- 100; MIN_CELLS <- 10   # as in script 17
DIS_THR <- 250; N_PERM <- 100; PERM_SEED <- 1                                                                         # as in script 23
N_WORKERS <- as.integer(Sys.getenv("ADSTML_WORKERS", unset = max(1L, min(8L, parallel::detectCores() - 2L))))

for (d in c(LOG_DIR, OUT_DIR, DERIVED_DIR, WORK_DIR, IN_DIR, SEC_DIR)) {
  if (!dir.exists(d)) {
    dir.create(d, recursive = TRUE)
  }
  if (!dir.exists(d)) {
    stop("Could not create directory; check that the path is writable: ", d)
  }
}

# ---- Log ----------------------------------------------------------------------
STAMP    <- format(Sys.time(), "%Y%m%d_%H%M%S")
LOG_FILE <- file.path(LOG_DIR, paste0("28_tutorial_cellchat_commot_", STAMP, ".log"))
PY_LOG   <- file.path(LOG_DIR, paste0("28_tutorial_commot_python_", STAMP, ".log"))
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
log_msg("R version: ", R.version.string)
for (p in c("Matrix", "CellChat", "FNN")) {
  if (!requireNamespace(p, quietly = TRUE)) {
    close(LOG_CON)
    stop("Package ", p, " is required (CellChat is installed by script 17)")
  }
  log_msg("  ", p, " ", as.character(packageVersion(p)))
}
cc_desc <- utils::packageDescription("CellChat")
log_msg("CellChat source commit: ", if (is.null(cc_desc$RemoteSha)) "(not recorded; installed from a clone of commit 75253cd)" else cc_desc$RemoteSha)
check(is.null(cc_desc$RemoteSha) || identical(cc_desc$RemoteSha, CELLCHAT_SHA), "installed CellChat is the pinned commit")
check(identical(as.character(packageVersion("CellChat")), "2.2.0.9001"), "CellChat version 2.2.0.9001")
suppressPackageStartupMessages({
  library(Matrix)
  library(CellChat)
})
for (f in c(DEMO_FILE, CCDB_FILE, DECOY_TAB, WORKER, WORKER23, PY)) {
  if (!file.exists(f)) {
    close(LOG_CON)
    stop("Input not found: ", f, " (run scripts 06, 11, 12 and 23 first)")
  }
}
check(unname(tools::md5sum(DEMO_FILE)) == DEMO_MD5, "ex_inputs.rda matches the checksum published on Zenodo")
check(unname(tools::md5sum(CCDB_FILE)) == CCDB_MD5, "CellChatDB.human.rda matches the checksum of script 06")

# =============================================================================
# Part 1: tutorial data, edges and decoys
# =============================================================================
log_msg("==== Part 1: data, edges and decoys ====")
env <- new.env()
load(DEMO_FILE, envir = env)
x <- env$ex_inputs
rm(env)
expr <- x$exprMat
anno <- as.data.frame(x$annoMat)
loca <- as.data.frame(x$locaMat)
check(identical(colnames(expr), as.character(anno$Barcode)) && nrow(loca) == ncol(expr), "expression, labels and coordinates are in the same spot order")
xy <- data.frame(x_um = loca$sdimx * ROW_UM, y_um = loca$sdimy * COL_UM, row.names = colnames(expr))
nn <- FNN::get.knn(as.matrix(xy), k = 6)$nn.dist
check(abs(median(nn[, 1]) - 100) < 1e-6 && abs(median(nn[, 6]) - 100) < 1e-6,
      "after conversion the median distance to the nearest and to the sixth-nearest spot is 100 um")
log_msg("Spots with all six nearest neighbours at 100 um: ", round(mean(apply(abs(nn - 100) < 1e-6, 1, all)), 3))
lab <- as.character(anno$Cluster)
log_msg("Section: ", nrow(expr), " genes x ", ncol(expr), " spots; labels: ", paste(names(table(lab)), table(lab), sep = " ", collapse = ", "))

dt <- read.csv(DECOY_TAB, stringsAsFactors = FALSE)
check(sum(dt$type == "real") == 767 && sum(dt$type != "real") == 4602, "decoy table of script 12: 767 real pairs and 4,602 decoys")
dt$lig <- sub("_.*", "", dt$LRpair)
dt$rec <- sub(".*_", "", dt$LRpair)
dt$edge <- paste(dt$sender, sub("_.*", "", dt$real), sub(".*_", "", dt$real), dt$receiver, sep = "|")
dt$dtype <- dt$type
es <- dt[, c("edge", "sender", "receiver", "set", "dtype", "lig", "rec")]
es <- es[order(match(es$edge, unique(es$edge)), es$set), ]
es$pair_id <- paste(es$lig, es$rec, sep = "|")
check(all(tapply(es$set, es$edge, function(s) identical(sort(s), seq_along(s) - 1L))), "each edge has set 0 (real) and sets 1-6 (decoys)")
# Homophilic real pairs (ligand = receptor) received swapped and matched decoys in script 12, not self-pair decoys. In CellChat and COMMOT a
# self-pair scores the square of one gene's expression, which a non-self decoy cannot match (in the AD cortex homophilic self-pair decoys
# were called most often), so these edges are left out here, as homophilic edges were compared only with self-pair decoys in the AD cortex.
homo_edges <- unique(es$edge[es$set == 0 & es$lig == es$rec])
log_msg("Homophilic real edges left out: ", length(homo_edges), " (", paste(homo_edges, collapse = ", "), ")")
es <- es[!es$edge %in% homo_edges, ]
check(length(unique(es$edge)) == 761, "761 non-homophilic edges remain")
genes_need <- unique(c(es$lig, es$rec))
check(all(genes_need %in% rownames(expr)), paste0("all ", length(genes_need), " ligand, receptor and decoy genes are in the expression matrix"))
log_msg("Edges ", length(unique(es$edge)), " (", length(unique(paste(es$sender, es$receiver)[es$set == 0])), " cell-type pairs); rows ", nrow(es),
        "; distinct gene pairs ", length(unique(es$pair_id)))

# =============================================================================
# Part 2: CellChat v2 (settings and database construction as in script 17)
# =============================================================================
log_msg("==== Part 2: CellChat v2 ====")
SETTINGS_CC <- paste0("cellchat=", substr(CELLCHAT_SHA, 1, 7), ";range=", INTERACTION_RANGE, ";scale=", SCALE_DISTANCE, ";contact=", CONTACT_RANGE,
                      ";nboot=", NBOOT, ";tutorial;um_from_array")
env <- new.env()
load(CCDB_FILE, envir = env)
db0 <- env$CellChatDB.human
rm(env)
dbi <- db0$interaction
real <- unique(es[es$set == 0, c("edge", "lig", "rec")])
hit <- match(paste(real$lig, real$rec), paste(dbi$ligand, dbi$receptor))
real$annotation <- ifelse(is.na(hit), "Secreted Signaling", dbi$annotation[hit])
log_msg("Real edges listed in CellChatDB with the same ligand and receptor gene: ", sum(!is.na(hit)), " of ", nrow(real),
        "; annotations used: ", paste(names(table(real$annotation)), table(real$annotation), sep = " ", collapse = ", "))
ft <- es
ft$annotation <- real$annotation[match(ft$edge, real$edge)]
ft$interaction_name <- paste0(ft$lig, "_", ft$rec, "__", gsub("[|]", ".", ft$edge), "__set", ft$set)
check(!anyDuplicated(ft$interaction_name), "interaction names are unique")
not_official <- setdiff(genes_need, db0$geneInfo$Symbol)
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
CC_CACHE <- file.path(WORK_DIR, "28_cellchat.rds")
if (file.exists(CC_CACHE) && identical(readRDS(CC_CACHE)$settings, SETTINGS_CC)) {
  net_cc <- readRDS(CC_CACHE)$net
  log_msg("CellChat result for these settings found; reused")
} else {
  t0 <- Sys.time()
  X <- Matrix(expr[genes_need, ], sparse = TRUE)
  meta <- data.frame(labels = lab, samples = SECTION, row.names = colnames(expr))
  future::plan("sequential")
  cc <- createCellChat(object = X, meta = meta, group.by = "labels", datatype = "spatial", coordinates = xy,
                       spatial.factors = data.frame(ratio = 1, tol = SPOT_SIZE / 2))
  cc@DB <- DB
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc, features = rownames(cc@data.signaling))
  cc <- computeCommunProb(cc, type = "truncatedMean", trim = 0.1, distance.use = TRUE, interaction.range = INTERACTION_RANGE,
                          scale.distance = SCALE_DISTANCE, contact.dependent = TRUE, contact.range = CONTACT_RANGE, nboot = NBOOT)
  cc <- filterCommunication(cc, min.cells = MIN_CELLS)
  pr <- cc@net$prob
  pv <- cc@net$pval
  grp <- dimnames(pr)[[1]]
  keep <- ft$interaction_name %in% dimnames(pr)[[3]] & ft$sender %in% grp & ft$receiver %in% grp
  idx <- ft[keep, ]
  net_cc <- data.frame(interaction_name = idx$interaction_name, sample = SECTION,
                       prob = pr[cbind(match(idx$sender, grp), match(idx$receiver, grp), match(idx$interaction_name, dimnames(pr)[[3]]))],
                       pval = pv[cbind(match(idx$sender, grp), match(idx$receiver, grp), match(idx$interaction_name, dimnames(pv)[[3]]))],
                       n_pairs_tested = dim(pr)[3], stringsAsFactors = FALSE)
  saveRDS(list(net = net_cc, settings = SETTINGS_CC), CC_CACHE)
  log_msg("CellChat finished in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " minutes")
}
net_cc <- merge(net_cc, ft[, c("interaction_name", "edge", "set", "dtype", "sender", "receiver")], by = "interaction_name")
check(nrow(net_cc) == nrow(ft), paste0("CellChat returned a value for every tested pair (", nrow(net_cc), " of ", nrow(ft), ")"))
net_cc$sig <- net_cc$pval < 0.05 & net_cc$prob > 0
log_msg("CellChat: prob = 0 in ", round(mean(net_cc$prob == 0), 3), " of tests; significant: ",
        paste0(names(tapply(net_cc$sig, net_cc$dtype, mean)), " ", round(tapply(net_cc$sig, net_cc$dtype, mean), 4), collapse = ", "))

# =============================================================================
# Part 3: COMMOT (functions of script 23; normalised expression exported as it is)
# =============================================================================
log_msg("==== Part 3: COMMOT ====")
SETTINGS_CM <- paste0("commot=0.0.3;mode=single_pair;dis_thr=", DIS_THR, ";nperm=", N_PERM, ";seed=", PERM_SEED, ";prenormalized;tutorial;um_from_array")
sdir <- file.path(IN_DIR, SECTION)
if (!dir.exists(sdir)) dir.create(sdir, recursive = TRUE)
if (!dir.exists(sdir)) stop("Could not create directory: ", sdir)
Matrix::writeMM(Matrix(expr[genes_need, ], sparse = TRUE), file.path(sdir, "counts.mtx"))
writeLines(genes_need, file.path(sdir, "genes.txt"))
write.csv(data.frame(barcode = colnames(expr), x_um = xy$x_um, y_um = xy$y_um, niche = lab), file.path(sdir, "spots.csv"), row.names = FALSE)
pu <- unique(es[, c("pair_id", "lig", "rec")])
check(!anyDuplicated(pu$pair_id), "gene-pair identifiers are unique")
write.csv(pu, file.path(IN_DIR, "pairs_unique.csv"), row.names = FALSE)
write.csv(es, file.path(IN_DIR, "edge_sets.csv"), row.names = FALSE)
write.csv(data.frame(section = SECTION), file.path(IN_DIR, "sections.csv"), row.names = FALSE)
t0 <- Sys.time()
st <- system2(PY, c(shQuote(WORKER), "--in_dir", shQuote(IN_DIR), "--out_dir", shQuote(SEC_DIR), "--log", shQuote(PY_LOG),
                    "--workers", N_WORKERS, "--dis_thr", DIS_THR, "--nperm", N_PERM, "--seed", PERM_SEED, "--n_check", 2,
                    "--settings", shQuote(SETTINGS_CM)))
if (file.exists(PY_LOG)) {
  for (l in readLines(PY_LOG, encoding = "UTF-8", warn = FALSE)) log_msg("[python] ", l)
}
check(identical(st, 0L), "COMMOT worker finished without error")
log_msg("COMMOT step took ", round(as.numeric(difftime(Sys.time(), t0, units = "hours")), 2), " hours")
net_cm <- read.csv(file.path(SEC_DIR, paste0(SECTION, ".csv")), stringsAsFactors = FALSE)
check(nrow(net_cm) == nrow(es) && all(net_cm$pval >= 0 & net_cm$pval <= 1), "COMMOT returned one row per edge and pair set, with p values in [0, 1]")
net_cm$sig <- net_cm$pval < 0.05 & net_cm$score > 0
log_msg("COMMOT: score = 0 in ", round(mean(net_cm$score == 0), 3), " of tests; significant: ",
        paste0(names(tapply(net_cm$sig, net_cm$dtype, mean)), " ", round(tapply(net_cm$sig, net_cm$dtype, mean), 4), collapse = ", "))

# =============================================================================
# Part 4: summaries (definitions of scripts 17 and 23)
# =============================================================================
log_msg("==== Part 4: summaries ====")
LAB <- c("swap_ligand", "swap_receptor", "matched")
summarise_method <- function(net, val, name) {
  pe <- aggregate(as.formula(paste("cbind(", val, ", sig) ~ edge + set + dtype + sender + receiver")), net, mean)
  er <- do.call(rbind, lapply(split(pe, pe$edge), function(d) {
    if (sum(d$dtype == "real") != 1) return(NULL)
    rv <- d[[val]][d$dtype == "real"]
    w <- function(tp) if (any(d$dtype == tp)) mean(rv > d[[val]][d$dtype == tp]) + 0.5 * mean(rv == d[[val]][d$dtype == tp]) else NA_real_
    data.frame(edge = d$edge[1], cp = paste(d$sender[1], d$receiver[1], sep = "-"), real = rv, n_decoy = sum(d$dtype != "real"),
               sig_real = d$sig[d$dtype == "real"], sig_decoy = mean(d$sig[d$dtype != "real"]),
               win_swap_ligand = w("swap_ligand"), win_swap_receptor = w("swap_receptor"), win_matched = w("matched"))
  }))
  summ <- do.call(rbind, lapply(LAB, function(tp) {
    w <- er[[paste0("win_", tp)]]
    ok <- !is.na(w)
    cpm <- tapply(w[ok] - 0.5, er$cp[ok], median)
    stt <- binom.test(sum(cpm > 0), max(1, sum(cpm != 0)))
    data.frame(decoy_type = tp, n_edges = sum(ok), win_mean = mean(w[ok]), n_cp = length(cpm), cp_real_higher = sum(cpm > 0),
               cp_decoy_higher = sum(cpm < 0), cp_tied = sum(cpm == 0), sign_p = stt$p.value,
               sig_rate_real = mean(net$sig[net$dtype == "real"]), sig_rate_decoy = mean(net$sig[net$dtype == tp]))
  }))
  for (i in seq_len(nrow(summ))) {
    log_msg("  ", name, " vs ", summ$decoy_type[i], ": mean win rate ", round(summ$win_mean[i], 3), "; cell-type pairs real higher ", summ$cp_real_higher[i],
            ", decoy higher ", summ$cp_decoy_higher[i], ", tied ", summ$cp_tied[i], " (of ", summ$n_cp[i], "), sign test p = ", signif(summ$sign_p[i], 3),
            "; significant ", round(summ$sig_rate_real[i], 4), " (real) vs ", round(summ$sig_rate_decoy[i], 4))
  }
  list(per_edge = er, summary = summ)
}
s_cc <- summarise_method(net_cc, "prob", "CellChat")
s_cm <- summarise_method(net_cm, "score", "COMMOT")
med_na <- function(v) if (all(is.na(v))) NA_real_ else median(v, na.rm = TRUE)
mech <- aggregate(cbind(rho_vs_real, rho_receptor) ~ edge + set + dtype, net_cm, med_na, na.action = na.pass)
q <- function(v) { v <- v[is.finite(v)]; c(n = length(v), median = median(v), q25 = unname(quantile(v, 0.25)), q75 = unname(quantile(v, 0.75)),
                                           frac_gt_0.95 = mean(v > 0.95)) }
msum <- do.call(rbind, c(lapply(LAB, function(tp) data.frame(metric = paste0("rho_real_vs_", tp), t(q(mech$rho_vs_real[mech$dtype == tp])))),
                         list(data.frame(metric = "rho_received_vs_receptor", t(q(mech$rho_receptor[mech$set == 0]))))))
for (i in seq_len(nrow(msum))) {
  log_msg("  COMMOT mechanism ", msum$metric[i], ": median ", round(msum$median[i], 3), " [", round(msum$q25[i], 3), ", ", round(msum$q75[i], 3), "] (n = ", msum$n[i], ")")
}
# Expression level and group specificity of the ligand in the sending group and of the receptor in the receiving group, by pair type:
# level = mean normalised expression over the group's spots; specificity = that mean divided by the mean over all spots of the section.
grp_mean <- sapply(sort(unique(lab)), function(g) Matrix::rowMeans(expr[genes_need, lab == g, drop = FALSE]))
all_mean <- Matrix::rowMeans(expr[genes_need, , drop = FALSE])
gs <- data.frame(edge = es$edge, set = es$set, dtype = es$dtype,
                 ligand_level = grp_mean[cbind(match(es$lig, genes_need), match(es$sender, colnames(grp_mean)))],
                 receptor_level = grp_mean[cbind(match(es$rec, genes_need), match(es$receiver, colnames(grp_mean)))])
gs$ligand_specificity <- gs$ligand_level / all_mean[match(es$lig, genes_need)]
gs$receptor_specificity <- gs$receptor_level / all_mean[match(es$rec, genes_need)]
check(!anyNA(gs[, 4:7]), "expression level and specificity computed for every pair")
gsum <- aggregate(cbind(ligand_level, receptor_level, ligand_specificity, receptor_specificity) ~ dtype, gs, median)
for (i in seq_len(nrow(gsum))) {
  log_msg("  ", gsum$dtype[i], ": median level ligand ", round(gsum$ligand_level[i], 3), ", receptor ", round(gsum$receptor_level[i], 3),
          "; median specificity ligand ", round(gsum$ligand_specificity[i], 3), ", receptor ", round(gsum$receptor_specificity[i], 3))
}
write.csv(gs, file.path(OUT_DIR, "28_gene_specificity_per_pair.csv"), row.names = FALSE)
write.csv(gsum, file.path(OUT_DIR, "28_gene_specificity_summary.csv"), row.names = FALSE)
write.csv(net_cc, file.path(OUT_DIR, "28_cellchat_per_section_pair.csv"), row.names = FALSE)
write.csv(s_cc$per_edge, file.path(OUT_DIR, "28_cellchat_per_edge.csv"), row.names = FALSE)
write.csv(s_cc$summary, file.path(OUT_DIR, "28_cellchat_summary.csv"), row.names = FALSE)
write.csv(net_cm, file.path(OUT_DIR, "28_commot_per_section_pair.csv"), row.names = FALSE)
write.csv(s_cm$per_edge, file.path(OUT_DIR, "28_commot_per_edge.csv"), row.names = FALSE)
write.csv(s_cm$summary, file.path(OUT_DIR, "28_commot_summary.csv"), row.names = FALSE)
write.csv(msum, file.path(OUT_DIR, "28_commot_mechanism_summary.csv"), row.names = FALSE)
write.csv(real, file.path(OUT_DIR, "28_real_edges_annotation.csv"), row.names = FALSE)
log_msg("Result tables written to ", OUT_DIR)
log_msg("Done.")
close(LOG_CON)
