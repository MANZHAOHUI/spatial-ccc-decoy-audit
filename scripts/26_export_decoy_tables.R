# =============================================================================
# 26_export_decoy_tables.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: export the decoy pairs that scripts 09 and 09b built, and that every downstream script used,
#          as two public tables. No new computation is done.
#   (1) 26_decoys_knockoff_AD.csv: the 40 decoys of every edge used by the decoy-calibrated inference
#       (scripts 09/09b). Homophilic edges take the homophilic self-pair decoys of 09b; all other edges
#       take the non-cognate swapped pairs and expression-matched gene pairs of 09.
#   (2) 26_decoys_audit_AD.csv: the 6 decoys of every edge used by the stMLnet replacement audit, the
#       kernel comparison, Stereo-seq, CellChat v2 and COMMOT (scripts 10, 13, 14, 16, 17, 21-24),
#       selected with the decoy_for() rule that is identical, word for word, in those scripts.
# Input:  DATA_DIR/derived/09_decoy_scores.rds, 09b_homophilic.rds.
# Output: two csv files under PROJ_DIR/results/09_decoy_knockoff/; log.
# Environment: base R only (R 4.2 or later). Run the whole script with the Source button.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")
OUT_DIR  <- file.path(PROJ_DIR, "results", "09_decoy_knockoff")
DERIVED_DIR <- file.path(DATA_DIR, "derived")

DECOY_FILE <- file.path(DERIVED_DIR, "09_decoy_scores.rds")
HOMO_FILE  <- file.path(DERIVED_DIR, "09b_homophilic.rds")
OUT_KO     <- file.path(OUT_DIR, "26_decoys_knockoff_AD.csv")
OUT_AUDIT  <- file.path(OUT_DIR, "26_decoys_audit_AD.csv")

N_EACH       <- 2          # as in scripts 10, 13, 14, 16, 17 and 21-24
N_DECOY_EACH <- 3 * N_EACH
K_DECOY      <- 40         # as in scripts 09 and 09b

# ---- Directories ------------------------------------------------------------
if (!dir.exists(DERIVED_DIR)) {
  stop("Data directory not found (intermediate results of scripts 09 and 09b): ", DERIVED_DIR)
}
for (d in c(LOG_DIR, OUT_DIR)) {
  if (!dir.exists(d)) {
    dir.create(d, recursive = TRUE)
  }
  if (!dir.exists(d)) {
    stop("Could not create directory; check that the path is writable: ", d)
  }
}

# ---- Log --------------------------------------------------------------------
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "26_export_decoys_%Y%m%d_%H%M%S.log"))
while (sink.number() > 0) sink()
LOG_CON <- file(LOG_FILE, open = "a", encoding = "UTF-8")
LOG_STATE <- new.env()
LOG_STATE$on <- TRUE
log_write <- function(txt) {
  if (isTRUE(LOG_STATE$on)) {
    cat(txt, file = LOG_CON)
    flush(LOG_CON)
  }
}
log_close <- function() {
  if (isTRUE(LOG_STATE$on)) {
    LOG_STATE$on <- FALSE
    while (sink.number() > 0) sink()
    close(LOG_CON)
  }
  options(error = NULL)
}
sink(LOG_CON, split = TRUE)
globalCallingHandlers(NULL)
globalCallingHandlers(
  message = function(m) log_write(conditionMessage(m)),
  warning = function(w) log_write(paste0("[warning] ", conditionMessage(w), "\n"))
)
options(error = function() {
  log_write(paste0("[error] ", geterrmessage()))
  log_close()
})
log_msg <- function(...) {
  cat(format(Sys.time(), "[%H:%M:%S] "), paste0(..., collapse = ""), "\n", sep = "")
}
check <- function(cond, what) {
  if (!isTRUE(cond)) {
    stop("Check failed: ", what)
  }
  log_msg("Check passed: ", what)
}
log_msg("Log file: ", LOG_FILE)
log_msg("R version: ", R.version.string)
for (f in c(DECOY_FILE, HOMO_FILE)) {
  if (!file.exists(f)) {
    stop("Input file not found: ", f)
  }
}

# ---- Read -------------------------------------------------------------------
dec  <- readRDS(DECOY_FILE)
homo <- readRDS(HOMO_FILE)
E <- dec$edges
check(nrow(E) == 180, "180 signalling edges")
check(identical(homo$edges_homophilic$edge, E$edge[E$ligand == E$receptor]),
      "homophilic edges of 09b are those of 09")
edge_cols <- function(i) {
  data.frame(edge = E$edge[i], sender = E$sender[i], ligand = E$ligand[i],
             receptor = E$receptor[i], receiver = E$receiver[i], stringsAsFactors = FALSE)
}

# ---- (1) The 40 decoys of the decoy-calibrated inference ---------------------
ko <- do.call(rbind, lapply(seq_len(nrow(E)), function(i) {
  if (E$ligand[i] == E$receptor[i]) {
    d <- homo$decoys_homophilic[[match(E$edge[i], homo$edges_homophilic$edge)]]
    type <- rep("homophilic_matched", nrow(d))
  } else {
    d <- dec$decoys[[i]]
    type <- ifelse(d$type == "matched", "matched",
                   ifelse(d$lig == E$ligand[i], "swap_receptor", "swap_ligand"))
  }
  cbind(edge_cols(i)[rep(1, nrow(d)), ], decoy_index = seq_len(nrow(d)),
        decoy_ligand = d$lig, decoy_receptor = d$rec, decoy_type = type, row.names = NULL)
}))
check(nrow(ko) == nrow(E) * K_DECOY,
      paste0(K_DECOY, " decoys per edge, ", nrow(E) * K_DECOY, " rows in all"))
log_msg("Decoy types (inference): ",
        paste(names(table(ko$decoy_type)), table(ko$decoy_type), sep = " = ", collapse = "; "))

# ---- (2) The 6 audit decoys (decoy_for() identical to scripts 10, 13, 14, 16, 17 and 21-24) ----
decoy_for <- function(i) {
  if (E$ligand[i] == E$receptor[i]) {
    d <- homo$decoys_homophilic[[match(E$edge[i], homo$edges_homophilic$edge)]]
    out <- d[seq_len(N_DECOY_EACH), c("lig", "rec")]
    out$dtype <- "homophilic"
    return(out)
  }
  d <- dec$decoys[[i]]
  nc <- d[d$type == "noncognate", ]
  rs <- head(nc[nc$lig == E$ligand[i], c("lig", "rec")], N_EACH)                                  # receptor-swapped
  ls_ <- head(nc[nc$rec == E$receptor[i] & nc$lig != E$ligand[i], c("lig", "rec")], N_EACH)     # ligand-swapped
  mt <- head(d[d$type == "matched", c("lig", "rec")], N_DECOY_EACH - nrow(rs) - nrow(ls_))       # filled with matched pairs if short
  rbind(cbind(rs, dtype = rep("swap_receptor", nrow(rs))), cbind(ls_, dtype = rep("swap_ligand", nrow(ls_))),
        cbind(mt, dtype = rep("matched", nrow(mt))))
}
au <- do.call(rbind, lapply(seq_len(nrow(E)), function(i) {
  d <- decoy_for(i)
  cbind(edge_cols(i)[rep(1, nrow(d)), ], decoy_index = seq_len(nrow(d)),
        decoy_ligand = d$lig, decoy_receptor = d$rec, decoy_type = d$dtype, row.names = NULL)
}))
check(nrow(au) == nrow(E) * N_DECOY_EACH,
      paste0(N_DECOY_EACH, " decoys per edge, ", nrow(E) * N_DECOY_EACH, " rows in all"))
log_msg("Decoy types (audit): ",
        paste(names(table(au$decoy_type)), table(au$decoy_type), sep = " = ", collapse = "; "))
n_pairs <- length(unique(c(paste(E$ligand, E$receptor), paste(au$decoy_ligand, au$decoy_receptor))))
check(n_pairs == 1090,
      paste0("audit pairs (real + decoy) comprise 1,090 distinct gene pairs, as in the log of script 23 (found ", n_pairs, ")"))

# ---- Write ------------------------------------------------------------------
write.csv(ko, OUT_KO, row.names = FALSE)
write.csv(au, OUT_AUDIT, row.names = FALSE)
log_msg("Written: ", OUT_KO)
log_msg("Written: ", OUT_AUDIT)
log_msg("Done.")
log_close()
