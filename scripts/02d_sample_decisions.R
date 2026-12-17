# =============================================================================
# 02d_sample_decisions.R
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Purpose: gather the evidence from the sample identity checks and, by rules written down in advance, fix each Visium sample's final
#       covariates and inclusion status, producing the sample table and spot metadata used by all downstream scripts.
#
# Evidence (each item is reproduced and asserted by this script):
#   (1) 02b: in 30 of 39 Visium samples the expression sex agrees with the supplementary table; the 9 disagreeing samples are
#       all 8 of batch Oct_2021 plus Dec_13_2021_Human1. Trisomy 21 agrees 10/10.
#   (2) Batch Oct_2021: samples 1-4 are on slide V10D07-124 and 5-8 on V10D07-125; the two samples at the same capture-area
#       position share a diagnosis; within each pair the recorded sexes differ, and each expression sex equals the other's record.
#       One whole-slide swap explains all 8 discrepancies.
#   (3) In the single-nucleus data (same brain bank, same frontal cortex), the expression sex of shared donors agrees with the case records;
#       both single-nucleus samples of 1993-16 (frontal and posterior cingulate) are female, whereas the Visium sample
#       Dec_13_2021_Human1, recorded as 1993-16, is male by expression.
#
# Rules:
#   R1 The 4 pairs of Oct_2021 (1-5, 2-6, 3-7, 4-8) exchange donor-level covariates; diagnoses are unchanged.
#      The slide block of these samples is recorded as the whole batch (Oct_2021), because which slide the data came from cannot be determined.
#   R2 The identity of Dec_13_2021_Human1 cannot be verified (it is not 1993-16, and who it is cannot be established);
#      it enters no analysis.
#   R3 The sample with abnormally low detection depth (script 02: median 398 genes per spot, 63% of spots
#      below 500 genes) is excluded from the primary analysis and restored in a sensitivity analysis. After the swap these data belong to donor 1991-6.
#   Sensitivity analysis: a further set excludes the whole Oct_2021 batch, to test whether conclusions depend on R1.
#
# Input: donor covariates and spot metadata from 02; identity check table from 02b; single-nucleus sample table and pooled counts from 02c.
# Output: final sample table (csv), single-nucleus sex check table (csv), shared-donor comparison table (csv),
#       corrected spot metadata (rds; all downstream scripts read this file).
# Environment: Windows + RStudio (R 4.2 or later), base R only.
# =============================================================================

# ---- Configuration (read explicitly on every run; nothing is cached) -----------
PROJ_DIR <- Sys.getenv("ADSTML_PROJ_DIR", unset = getwd())   # repository root (the working directory once the .Rproj file is opened in RStudio)
DATA_DIR <- Sys.getenv("ADSTML_DATA_DIR", unset = file.path(PROJ_DIR, "data"))   # raw downloads and intermediate files
LOG_DIR  <- file.path(PROJ_DIR, "logs")
OUT_DIR  <- file.path(PROJ_DIR, "results", "02d_decisions")
DERIVED_DIR <- file.path(DATA_DIR, "derived")

DONOR_FILE    <- file.path(PROJ_DIR, "results", "02_metadata_qc", "02_donor_covariates.csv")
SPOT_FILE     <- file.path(DERIVED_DIR, "02_spot_metadata.rds")
IDENTITY_FILE <- file.path(PROJ_DIR, "results", "02b_identity", "02b_sample_identity.csv")
SN_SAMPLES    <- file.path(PROJ_DIR, "results", "02c_snrna", "02c_snrna_samples.csv")
SN_PB         <- file.path(DERIVED_DIR, "02c_snrna_pseudobulk_counts.rds")

Y_GENES <- c("RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y", "ZFY", "NLGN4Y")

OCT_PAIRS <- data.frame(a = paste0("Oct_2021_", 1:4), b = paste0("Oct_2021_", 5:8),
                        stringsAsFactors = FALSE)
UNVERIFIABLE <- "Dec_13_2021_Human1"
UNVERIFIABLE_RECORDED_DONOR <- "1993-16"
LOW_QUALITY  <- "Oct_2021_1"

# what is exchanged are attributes of the donor; properties of the data such as spot counts are not exchanged
DONOR_ATTRS <- c("donor_id", "Age", "Sex", "PMI", "RIN", "Braak", "Plaque", "APOE",
                 "Neuropath_Dx1", "Neuropath_Dx2", "Clinical", "Age_90plus",
                 "copath", "copath_vascular")

# ---- Directories --------------------------------------------------------------
for (d in c(PROJ_DIR, DATA_DIR, LOG_DIR, OUT_DIR, DERIVED_DIR)) {
  if (!dir.exists(d)) {
    dir.create(d, recursive = TRUE)
  }
  if (!dir.exists(d)) {
    stop("目录创建失败，请检查盘符是否存在、路径是否可写：", d)
  }
}

# ---- Log: console output, messages, warnings and errors all go to the log file --
LOG_FILE <- file.path(LOG_DIR, format(Sys.time(), "02d_decisions_%Y%m%d_%H%M%S.log"))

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
  warning = function(w) log_write(paste0("[警告] ", conditionMessage(w), "\n"))
)
options(error = function() {
  log_write(paste0("[错误] ", geterrmessage()))
  log_close()
})

log_msg <- function(...) {
  cat(format(Sys.time(), "[%H:%M:%S] "), paste0(..., collapse = ""), "\n", sep = "")
}

check <- function(cond, what) {
  if (!isTRUE(cond)) {
    stop("核对不通过：", what)
  }
  log_msg("核对通过：", what)
}

log_msg("日志文件：", LOG_FILE)
log_msg("R 版本：", R.version.string)

for (f in c(DONOR_FILE, SPOT_FILE, IDENTITY_FILE, SN_SAMPLES, SN_PB)) {
  if (!file.exists(f)) {
    stop("找不到输入文件：", f, "（需先运行 02、02b、02c）")
  }
}

donor <- read.csv(DONOR_FILE, stringsAsFactors = FALSE)
ident <- read.csv(IDENTITY_FILE, stringsAsFactors = FALSE)
check(nrow(donor) == 39 && setequal(donor$Sample, ident$Sample), "02 与 02b 的 39 个样本一致")
ident <- ident[match(donor$Sample, ident$Sample), ]
check(all(ident$Sex == donor$Sex), "02b 表中的记录性别与 02 一致")

# =============================================================================
# Part 1: sex check in the single-nucleus data
# =============================================================================
log_msg("==== 第一部分：单核数据的表达性别 ====")

sn <- read.csv(SN_SAMPLES, stringsAsFactors = FALSE, colClasses = "character")
pb <- readRDS(SN_PB)
check(setequal(colnames(pb), sn$sample_id), "单核合并计数与样本表一致")
sn <- sn[match(colnames(pb), sn$sample_id), ]
check(all(c("XIST", Y_GENES) %in% rownames(pb)), "XIST 与 Y 特有基因均在单核数据中")

sn$donor <- ifelse(is.na(sn$CaseYear) | sn$CaseYear %in% c("", "NA"),
                   paste0("MD-", sn$CaseNum), paste(sn$CaseYear, sn$CaseNum, sep = "-"))
cpm <- sweep(pb, 2, colSums(pb), "/") * 1e6
sn$XIST_cpm <- cpm["XIST", ]
sn$chrY_cpm <- colSums(cpm[Y_GENES, , drop = FALSE])
sn$sex_log2ratio <- log2((sn$chrY_cpm + 1) / (sn$XIST_cpm + 1))
sn$Sex_expr <- ifelse(sn$sex_log2ratio > 0, "M", "F")
sn$Sex_match <- sn$Sex_expr == sn$Sex
log_msg("单核 ", nrow(sn), " 个样本：表达性别与记录一致 ", sum(sn$Sex_match), " 个")
if (any(!sn$Sex_match)) {
  log_msg("单核中表达性别与记录不一致的样本（构建解卷积参考时另行处理）：")
  print(sn[!sn$Sex_match, c("sample_id", "donor", "Region", "Sex", "Sex_expr",
                            "XIST_cpm", "chrY_cpm", "sex_log2ratio")], row.names = FALSE)
}
amb <- sn[abs(sn$sex_log2ratio) < 1, c("sample_id", "donor", "Region", "Sex", "XIST_cpm", "chrY_cpm", "sex_log2ratio")]
if (nrow(amb) > 0) {
  log_msg("单核中 XIST 与 Y 基因比值接近 1、性别信号不清的样本（提示可能混有他人细胞）：")
  print(amb, row.names = FALSE)
}
write.csv(sn[, c("sample_id", "donor", "Region", "DX", "Sex", "XIST_cpm", "chrY_cpm",
                 "sex_log2ratio", "Sex_expr", "Sex_match")],
          file.path(OUT_DIR, "02d_snrna_sex_check.csv"), row.names = FALSE)

# donors shared with Visium: single-nucleus expression sex, recorded sex, Visium expression sex
ov <- intersect(donor$donor_id, sn$donor)
log_msg("与 Visium 重叠的供者 ", length(ov), " 位")
ovt <- do.call(rbind, lapply(ov, function(d) {
  s <- sn[sn$donor == d, ]
  v <- ident[ident$donor_id == d, ]
  data.frame(donor = d, visium_sample = v$Sample, Diagnosis = v$Diagnosis,
             sex_record = v$Sex, sex_visium_expr = v$Sex_expr,
             sex_snrna_expr = paste(paste0(s$Region, ":", s$Sex_expr), collapse = " "),
             stringsAsFactors = FALSE)
}))
ovt <- ovt[order(ovt$Diagnosis, ovt$donor), ]
print(ovt, row.names = FALSE)
write.csv(ovt, file.path(OUT_DIR, "02d_overlap_donors.csv"), row.names = FALSE)

sn_1993 <- sn[sn$donor == UNVERIFIABLE_RECORDED_DONOR, ]
check(nrow(sn_1993) >= 1 && all(sn_1993$Sex_expr == "F") && all(sn_1993$Sex == "F"),
      paste0("单核数据中供者 ", UNVERIFIABLE_RECORDED_DONOR, " 的全部样本（", nrow(sn_1993),
             " 份）表达与记录均为女性"))
check(ident$Sex_expr[ident$Sample == UNVERIFIABLE] == "M" &&
        donor$donor_id[donor$Sample == UNVERIFIABLE] == UNVERIFIABLE_RECORDED_DONOR,
      paste0(UNVERIFIABLE, " 记录为 ", UNVERIFIABLE_RECORDED_DONOR, "，表达为男性：二者不是同一人"))

# =============================================================================
# Part 2: item-by-item check of the Oct_2021 swap pattern
# =============================================================================
log_msg("==== 第二部分：Oct_2021 批次 ====")

g <- function(s, col) donor[[col]][donor$Sample == s]
gi <- function(s, col) ident[[col]][ident$Sample == s]
mism <- donor$Sample[ident$Sex_expr != donor$Sex]
check(setequal(mism, c(OCT_PAIRS$a, OCT_PAIRS$b, UNVERIFIABLE)),
      "表达性别与记录不一致的样本恰为 Oct_2021 全部 8 个加 Dec_13_2021_Human1")
for (k in seq_len(nrow(OCT_PAIRS))) {
  a <- OCT_PAIRS$a[k]; b <- OCT_PAIRS$b[k]
  check(g(a, "Diagnosis") == g(b, "Diagnosis") && g(a, "CaptureArea") == g(b, "CaptureArea") &&
          g(a, "Slide") == "V10D07-124" && g(b, "Slide") == "V10D07-125",
        paste0(a, " 与 ", b, "：诊断相同（", g(a, "Diagnosis"), "）、捕获区相同、分处两张芯片"))
  check(g(a, "Sex") != g(b, "Sex") && gi(a, "Sex_expr") == g(b, "Sex") && gi(b, "Sex_expr") == g(a, "Sex"),
        paste0(a, " 与 ", b, "：记录性别相反，各自的表达性别等于对方的记录性别"))
}

# =============================================================================
# Part 3: build the final sample table by the rules
# =============================================================================
log_msg("==== 第三部分：最终样本表 ====")

final <- donor
final$donor_id_recorded <- donor$donor_id
final$block <- final$Slide
final$identity_note <- "表达性别与记录一致"

# R1: pairwise exchange of donor-level covariates in Oct_2021
for (k in seq_len(nrow(OCT_PAIRS))) {
  ia <- which(final$Sample == OCT_PAIRS$a[k]); ib <- which(final$Sample == OCT_PAIRS$b[k])
  for (col in DONOR_ATTRS) {
    tmp <- final[[col]][ia]
    final[[col]][ia] <- final[[col]][ib]
    final[[col]][ib] <- tmp
  }
  final$identity_note[c(ia, ib)] <- paste0("Oct_2021 两张芯片整片对调：", OCT_PAIRS$a[k], " 与 ",
                                           OCT_PAIRS$b[k], " 互换供者协变量")
}
is_oct <- final$Sample %in% c(OCT_PAIRS$a, OCT_PAIRS$b)
final$block[is_oct] <- "Oct_2021"

# R2: identity cannot be verified
iu <- which(final$Sample == UNVERIFIABLE)
final$identity_note[iu] <- paste0("身份无法核实：表达为男性，而记录供者 ", UNVERIFIABLE_RECORDED_DONOR,
                                  " 在三份记录与单核数据中均为女性")

# inclusion status
final$in_primary <- TRUE
final$exclusion_reason <- ""
final$in_primary[iu] <- FALSE
final$exclusion_reason[iu] <- "身份无法核实"
il <- which(final$Sample == LOW_QUALITY)
final$in_primary[il] <- FALSE
final$exclusion_reason[il] <- "斑点检出深度异常低（每斑点检出基因中位数 398）"
final$in_sens_with_lowq <- final$in_primary | final$Sample == LOW_QUALITY
final$in_sens_no_oct    <- final$in_primary & !is_oct
final$Sex_expr <- ident$Sex_expr

# assertion: after correction, recorded and expression sex agree everywhere except for the unverifiable sample
ok <- final$Sample != UNVERIFIABLE
check(all(final$Sex[ok] == final$Sex_expr[ok]), "按 R1 修正后，其余 38 个样本记录性别与表达性别全部一致")
check(identical(final$Diagnosis, donor$Diagnosis), "诊断标签未被改动")
check(!anyDuplicated(final$donor_id), "修正后每个供者仍只对应一个样本")

log_msg("各分析集样本数（按诊断）：")
dx_lv <- c("Control", "earlyAD", "AD", "AD_DS")
cnt <- rbind(
  全部     = table(factor(final$Diagnosis, dx_lv)),
  主分析   = table(factor(final$Diagnosis[final$in_primary], dx_lv)),
  纳回低质 = table(factor(final$Diagnosis[final$in_sens_with_lowq], dx_lv)),
  排除Oct  = table(factor(final$Diagnosis[final$in_sens_no_oct], dx_lv))
)
print(cbind(cnt, 合计 = rowSums(cnt)))

log_msg("被修正或排除的样本：")
print(final[is_oct | !final$in_primary,
            c("Sample", "Diagnosis", "donor_id_recorded", "donor_id", "Sex", "Age", "RIN",
              "in_primary", "exclusion_reason")], row.names = FALSE)

write.csv(final, file.path(OUT_DIR, "02d_sample_table.csv"), row.names = FALSE)
log_msg("最终样本表：", file.path(OUT_DIR, "02d_sample_table.csv"))

# =============================================================================
# Part 4: corrected spot metadata
# =============================================================================
log_msg("==== 第四部分：斑点元数据 ====")

spot <- readRDS(SPOT_FILE)
n0 <- nrow(spot); rn0 <- rownames(spot)
fi <- match(spot$Sample, final$Sample)
check(!anyNA(fi), "每个斑点都能对应到最终样本表")
for (col in DONOR_ATTRS) {
  spot[[col]] <- final[[col]][fi]
}
spot$block <- final$block[fi]
spot$in_primary <- final$in_primary[fi]
spot$in_sens_with_lowq <- final$in_sens_with_lowq[fi]
spot$in_sens_no_oct <- final$in_sens_no_oct[fi]
check(nrow(spot) == n0 && identical(rownames(spot), rn0), "斑点数与条码顺序不变")
check(identical(as.character(spot$Diagnosis), as.character(final$Diagnosis[fi])), "斑点诊断标签与样本表一致")
check(all(tapply(spot$Sex, spot$Sample, function(x) length(unique(x)) == 1)), "每个样本内性别取值唯一")
saveRDS(spot, file.path(DERIVED_DIR, "02d_spot_metadata.rds"))
log_msg("修正后的斑点元数据：", file.path(DERIVED_DIR, "02d_spot_metadata.rds"),
        "（", nrow(spot), " 行 × ", ncol(spot), " 列）。下游一律读这一份，不再读 02 号的斑点表")
log_msg("主分析斑点数：", format(sum(spot$in_primary), big.mark = ","))

log_msg("02d 号脚本完成")
log_close()
