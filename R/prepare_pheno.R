#!/usr/bin/env Rscript
# =============================================================================
# prepare_pheno.R  -  MCPS phenotype preparation (job 20); base R only
# =============================================================================
# Builds edu, height and bmi from MCPS BASELINE.csv for the QC'd ancestry
# sample, applies the documented exclusions, then residualises and
# standardises exactly as the consortium's scripts/1_PreparePheno.R:
#     pheno ~ Sex * (age + I(age^2)) + PC1 + ... + PC10,  na.action = na.exclude
#     residuals -> scale()
# and writes the consortium's outputs:
#     <cohort>.vQTL.pheno      FID IID <phenos>      (tab, NA for missing)
#     <cohort>_descStats.csv   raw + residualised descriptive statistics
# plus MCPS-specific files:
#     <cohort>_covars.txt      FID IID Sex age PC1..PC10 (Sex 1 male, 2 female; LDAK --sexfile)
#     <cohort>_pheno_covar.txt the pre-residualisation table (stays in the project)
#     phenotype_counts.tsv     aggregate counts for the report
#
# base R is used because data.table/psych may not be installed in the job
# image; skew and kurtosis replicate psych::skew / psych::kurtosi (type 3).
#
# Usage: Rscript prepare_pheno.R <baseline.csv> <idmap.tsv> <keep> <pcs.tsv> <out_dir>
# Settings come from environment variables set by config/mcps.env.
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5) stop("usage: prepare_pheno.R baseline.csv idmap.tsv keep pcs.tsv out_dir")
baseline_file <- args[1]; idmap_file <- args[2]; keep_file <- args[3]
pcs_file <- args[4]; out_dir <- args[5]

env_num <- function(name) {
  v <- Sys.getenv(name)
  if (v == "") stop("environment variable ", name, " is not set")
  as.numeric(v)
}
cohort  <- Sys.getenv("COHORT", "MCPS")
phenos  <- strsplit(Sys.getenv("PHENOS", "edu height bmi"), " ")[[1]]
n_pcs   <- env_num("PCA_COVAR_N")
lims    <- list(height = c(env_num("HEIGHT_MIN"), env_num("HEIGHT_MAX")),
                weight = c(env_num("WEIGHT_MIN"), env_num("WEIGHT_MAX")),
                bmi    = c(env_num("BMI_MIN"), env_num("BMI_MAX")))
edu_pairs <- strsplit(strsplit(Sys.getenv("EDU_MAP"), " ")[[1]], ":")
edu_map <- setNames(as.numeric(sapply(edu_pairs, `[`, 2)), sapply(edu_pairs, `[`, 1))

# SOP: round to the nearest cm and kg; round half up (R's round() is half-to-even)
round_half_up <- function(x) floor(x + 0.5)

# ---- inputs --------------------------------------------------------------------
base  <- read.csv(baseline_file, check.names = FALSE, stringsAsFactors = FALSE,
                  colClasses = c(PATID = "character"))
idmap <- read.delim(idmap_file, stringsAsFactors = FALSE, colClasses = "character")
keep  <- read.table(keep_file, header = FALSE, comment.char = "#", stringsAsFactors = FALSE,
                    colClasses = "character")[[2]]
pcs   <- read.delim(pcs_file, stringsAsFactors = FALSE, colClasses = c(FID = "character", IID = "character"))

ids <- data.frame(IID = keep, stringsAsFactors = FALSE)
ids$PATID <- idmap$PATID[match(ids$IID, idmap$IID)]
if (anyNA(ids$PATID)) stop(sum(is.na(ids$PATID)), " kept samples have no PATID in the ID map")
b <- base[match(ids$PATID, base$PATID), ]
if (anyNA(b$PATID)) stop("kept samples missing from the baseline file")

counts <- list()
cnt <- function(key, n) counts[[key]] <<- n

# ---- phenotypes -------------------------------------------------------------------
height <- round_half_up(as.numeric(b$HEIGHT))
weight <- round_half_up(as.numeric(b$WEIGHT))
cnt("height_recorded", sum(!is.na(height)))
cnt("weight_recorded", sum(!is.na(weight)))
bad_h <- !is.na(height) & (height < lims$height[1] | height > lims$height[2])
bad_w <- !is.na(weight) & (weight < lims$weight[1] | weight > lims$weight[2])
cnt("height_implausible_excluded", sum(bad_h))
cnt("weight_implausible_excluded", sum(bad_w))
height[bad_h] <- NA
weight[bad_w] <- NA
bmi <- weight / (height / 100)^2
bad_b <- !is.na(bmi) & (bmi < lims$bmi[1] | bmi > lims$bmi[2])
cnt("bmi_implausible_excluded", sum(bad_b))
bmi[bad_b] <- NA

edugp <- as.character(b$EDUGP)
edu <- unname(edu_map[edugp])
cnt("edugp_recorded", sum(!is.na(b$EDUGP) & b$EDUGP != ""))
cnt("edugp_unmapped", sum(!is.na(b$EDUGP) & b$EDUGP != "" & is.na(edu)))

df <- data.frame(FID = ids$IID, IID = ids$IID,
                 edu = edu, height = height, bmi = bmi,
                 age = as.numeric(b$AGE),
                 Sex = ifelse(b$MALE == 1, 1, ifelse(b$MALE == 0, 2, NA)),
                 stringsAsFactors = FALSE)
pc_cols <- paste0("PC", seq_len(max(n_pcs, sum(grepl("^PC[0-9]+$", names(pcs))))))
df <- cbind(df, pcs[match(df$IID, pcs$IID), intersect(pc_cols, names(pcs)), drop = FALSE])
if (anyNA(df[, paste0("PC", seq_len(n_pcs))])) stop("kept samples without PCs")

# Consortium check: Sex coded 1/2 only
invalid_vals <- setdiff(unique(df$Sex), c(1, 2, NA))
if (length(invalid_vals) > 0) stop("Invalid values in Sex: ", paste(invalid_vals, collapse = ", "))

# ---- residualise (consortium 1_PreparePheno.R) ---------------------------------------------
covars <- c("age", "Sex", paste0("PC", seq_len(n_pcs)))
other_covars <- covars[!covars %in% c("Sex", "age")]
resid_df <- df[, c("FID", "IID")]
for (ph in phenos) {
  formula <- as.formula(paste(ph, "~ Sex * (age + I(age^2)) +", paste(other_covars, collapse = " + ")))
  model <- lm(formula, data = df, na.action = na.exclude)
  resid_df[[ph]] <- as.numeric(scale(resid(model)))
}

# ---- descriptive statistics (consortium columns; psych type-3 skew/kurtosis) -----------------
skew3 <- function(x) {
  x <- x[!is.na(x)]; n <- length(x); m <- mean(x)
  m2 <- sum((x - m)^2) / n; m3 <- sum((x - m)^3) / n
  (m3 / m2^1.5) * ((n - 1) / n)^1.5
}
kurt3 <- function(x) {
  x <- x[!is.na(x)]; n <- length(x); m <- mean(x)
  m2 <- sum((x - m)^2) / n; m4 <- sum((x - m)^4) / n
  (m4 / m2^2) * (1 - 1 / n)^2 - 3
}
desc_stats <- function(data) {
  data.frame(
    phenotype = names(data),
    N = sapply(data, function(x) sum(!is.na(x))),
    Mean = sapply(data, function(x) mean(x, na.rm = TRUE)),
    Var = sapply(data, function(x) var(x, na.rm = TRUE)),
    SD = sapply(data, function(x) sd(x, na.rm = TRUE)),
    Min = sapply(data, function(x) min(x, na.rm = TRUE)),
    Max = sapply(data, function(x) max(x, na.rm = TRUE)),
    Skew = sapply(data, skew3),
    Kurtosis = sapply(data, kurt3),
    NAs = sapply(data, function(x) sum(is.na(x))),
    stringsAsFactors = FALSE)
}
get_covar_stats <- function(pheno_vec) {
  keep <- !is.na(pheno_vec)
  data.frame(Mean_age = mean(df$age[keep], na.rm = TRUE),
             SD_age = sd(df$age[keep], na.rm = TRUE),
             N_male = sum(df$Sex[keep] == 1, na.rm = TRUE),
             N_female = sum(df$Sex[keep] == 2, na.rm = TRUE))
}
raw_phen  <- cbind(desc_stats(df[, phenos, drop = FALSE]),
                   do.call(rbind, lapply(phenos, function(ph) get_covar_stats(df[[ph]]))))
vqtl_phen <- cbind(desc_stats(resid_df[, phenos, drop = FALSE]),
                   do.call(rbind, lapply(phenos, function(ph) get_covar_stats(resid_df[[ph]]))))
raw_phen$Data <- "raw_phen"
vqtl_phen$Data <- "vqtl_phen"
cols_order <- c("phenotype", "Data", setdiff(names(raw_phen), c("phenotype", "Data")))
all_stats <- rbind(raw_phen[, cols_order], vqtl_phen[, cols_order])

# ---- outputs ------------------------------------------------------------------------
w <- function(x, f, sep = "\t") write.table(x, file.path(out_dir, f), sep = sep, quote = FALSE,
                                            row.names = FALSE, na = "NA")
w(resid_df, paste0(cohort, ".vQTL.pheno"))
w(all_stats, paste0(cohort, "_descStats.csv"), sep = ",")
w(df[, c("FID", "IID", "Sex", "age", paste0("PC", seq_len(n_pcs)))], paste0(cohort, "_covars.txt"))
w(df, paste0(cohort, "_pheno_covar.txt"))

edu_tab <- table(factor(df$edu, levels = sort(unique(edu_map))), useNA = "ifany")
edu_names <- names(edu_tab); edu_names[is.na(edu_names)] <- "missing"
for (i in seq_along(edu_tab)) cnt(paste0("edu_years_", edu_names[i]), as.integer(edu_tab[i]))
for (ph in phenos) cnt(paste0("analysed_", ph), sum(!is.na(resid_df[[ph]])))
cnt("samples", nrow(df))
w(data.frame(item = names(counts), n = unlist(counts)), "phenotype_counts.tsv")
cat("Wrote", paste0(cohort, ".vQTL.pheno"), "for", nrow(df), "samples\n")
