source("/home/joern/Aktuell/HelsinkiEpigeneticcs/08AnalyseProgramme/R/main_HelsinkiEpigenetics.R")

library(readr)
library(caret)
library(matrixStats)
library(miceRanger)

trainDF <- read_csv("Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples_First_training.csv")
validDF <- read_csv("Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples_First_validation.csv")

siteCols  <- grep("^(cg|ch\\.)", names(trainDF), value = TRUE)                                # methylation sites
otherCols <- setdiff(names(trainDF), grep("^(cg|ch\\.|rs)", names(trainDF), value = TRUE))     # NP, sample info; rs probes dropped

Xtr <- as.matrix(trainDF[, siteCols])
scaleFactor <- if (max(Xtr, na.rm = TRUE) > 1) 100 else 1      # percent -> beta scale for thresholds
Xtr <- Xtr / scaleFactor

filterLog <- data.frame(Step = "Start", Removed = NA, Remaining = ncol(Xtr))
addLog <- function(log, step, nBefore, nAfter)
  rbind(log, data.frame(Step = step, Removed = nBefore - nAfter, Remaining = nAfter))

#################################### Outliers -> NA (limits from training, all sites) ####################################
nNA_orig_tr <- sum(is.na(Xtr))

qIQR   <- colQuantiles(Xtr, probs = c(0.25, 0.75), na.rm = TRUE)
iqr    <- qIQR[, 2] - qIQR[, 1]
lowLim <- setNames(qIQR[, 1] - 3 * iqr, colnames(Xtr))
upLim  <- setNames(qIQR[, 2] + 3 * iqr, colnames(Xtr))
# Sites with IQR = 0 (mostly identical values): no outlier marking, otherwise every deviating value would be removed
lowLim[!is.na(iqr) & iqr == 0] <- -Inf
upLim[!is.na(iqr) & iqr == 0]  <-  Inf

setOutliersNA <- function(X, lo, up) {
  out <- sweep(X, 2, lo[colnames(X)], "<") | sweep(X, 2, up[colnames(X)], ">")
  out[is.na(out)] <- FALSE
  X[out] <- NA
  attr(X, "nOutliers") <- sum(out)
  X
}
Xtr <- setOutliersNA(Xtr, lowLim, upLim)
nOut_tr     <- attr(Xtr, "nOutliers")
nValues_tr  <- length(Xtr)
cat(nOut_tr, "training values (", round(100 * nOut_tr / nValues_tr, 3), "%) set to missing as outliers\n")

#################################### (i) Missing values (incl. outliers) ####################################
naLimit <- 0.2
n0  <- ncol(Xtr)
Xtr <- Xtr[, colMeans(is.na(Xtr)) <= naLimit, drop = FALSE]
filterLog <- addLog(filterLog, "(i) >20% missing (incl. outliers)", n0, ncol(Xtr))

#################################### (ii) Non-variable sites ####################################
rangeLimit <- 0.05
q         <- colQuantiles(Xtr, probs = c(0.05, 0.95), na.rm = TRUE)
range5_95 <- setNames(q[, 2] - q[, 1], colnames(Xtr))
rangeSensitivity <- data.frame(Threshold = c(0.03, 0.05, 0.10, 0.15),
                               Retained  = sapply(c(0.03, 0.05, 0.10, 0.15),
                                                  function(l) sum(range5_95 >= l)))
print(rangeSensitivity)
hist(range5_95, breaks = 200, main = "", xlab = "5th-95th percentile range (beta)")
abline(v = rangeLimit, col = "red", lty = 2)

n0  <- ncol(Xtr)
Xtr <- Xtr[, range5_95 >= rangeLimit, drop = FALSE]
filterLog <- addLog(filterLog, "(ii) non-variable", n0, ncol(Xtr))

#################################### (iii) Supervised: |delta beta| ####################################
NP <- factor(trainDF$NP)
stopifnot(nlevels(NP) == 2)
print(table(NP))                                          # levels(NP)[2] must be "with NP"
medNoNP   <- colMedians(Xtr[NP == levels(NP)[1], , drop = FALSE], na.rm = TRUE)
medNP     <- colMedians(Xtr[NP == levels(NP)[2], , drop = FALSE], na.rm = TRUE)
deltaBeta <- setNames(medNP - medNoNP, colnames(Xtr))

deltaLimit <- 0.05
print(sapply(c(0.03, 0.05, 0.10), function(l) sum(abs(deltaBeta) >= l)))
n0  <- ncol(Xtr)
Xtr <- Xtr[, abs(deltaBeta) >= deltaLimit, drop = FALSE]
filterLog <- addLog(filterLog, "(iii) |delta beta| < 0.05", n0, ncol(Xtr))

#################################### Validation: same sites, same outlier limits ####################################
Xva <- as.matrix(validDF[, colnames(Xtr)]) / scaleFactor
Xva <- setOutliersNA(Xva, lowLim, upLim)
nOut_va <- attr(Xva, "nOutliers")

missingInfo <- data.frame(
  Set                 = c("training (all sites)", "training (retained sites)", "validation (retained sites)"),
  Outliers_n          = c(nOut_tr, NA, nOut_va),
  Outliers_pct        = round(100 * c(nOut_tr / nValues_tr, NA, nOut_va / length(Xva)), 3),
  Missing_before_imp  = c(NA, sum(is.na(Xtr)), sum(is.na(Xva))),
  Missing_pct         = round(100 * c(NA, mean(is.na(Xtr)), mean(is.na(Xva))), 3))
print(missingInfo)

#################################### Imputation (miceRanger): fit on training, apply to validation ####################################
# Either this or the next, missRanger
# Only methylation sites are used; NP and sample info are NOT predictors (no label leakage).

mImp  <- 5
nCore <- mImp # 2 # min(mImp, parallel::detectCores() - 1)

# Training median per site (observed training values only)
trMed <- colMedians(Xtr, na.rm = TRUE)
names(trMed) <- colnames(Xtr)
length(trMed)

# miceRanger builds models only for sites with NA in training;
# validation NAs at other sites are pre-filled with the training median (no leakage)
sitesWithModel <- colnames(Xtr)[colSums(is.na(Xtr)) > 0]
noModelNA <- setdiff(colnames(Xva)[colSums(is.na(Xva)) > 0], sitesWithModel)
for (s in noModelNA) Xva[is.na(Xva[, s]), s] <- trMed[s]
cat(length(noModelNA), "validation sites pre-filled with training median (no imputation model)\n")

dfTr <- as.data.frame(Xtr)
dfVa <- as.data.frame(Xva)

impRuns <- lapply(seq_len(mImp), function(i) {
  options(ranger.num.threads = nCore)
  set.seed(42 + i)
  obj <- miceRanger::miceRanger(dfTr, m = 1, maxiter = 5,
                                returnModels = TRUE, num.trees = 100,
                                parallel = TRUE, verbose = FALSE)
  tr <- as.matrix(as.data.frame(miceRanger::completeData(obj)[[1]]))[, colnames(Xtr)]
  va <- as.matrix(as.data.frame(miceRanger::impute(dfVa, obj, verbose = FALSE)$imputedData[[1]]))[, colnames(Xtr)]
  list(tr = tr, va = va)
})

# Check for failed workers
failed <- sapply(impRuns, function(r) inherits(r, "try-error") || is.null(r$tr))
if (any(failed)) stop("Imputation failed in run(s): ", paste(which(failed), collapse = ", "),
                      "\n", paste(unique(as.character(impRuns[failed])), collapse = "\n"))

# Average over the m imputations
XtrImp <- Reduce(`+`, lapply(impRuns, `[[`, "tr")) / mImp
XvaImp <- Reduce(`+`, lapply(impRuns, `[[`, "va")) / mImp

stopifnot(!anyNA(XtrImp), !anyNA(XvaImp))
cat("Imputation done:", sum(is.na(Xtr)), "training and", sum(is.na(Xva)), "validation values imputed\n")



# #################################### Imputation (missRanger): fit on training, apply to validation ####################################
# # Only methylation sites are used; NP and sample info are NOT predictors (no label leakage).
# library(missRanger)
# stopifnot(packageVersion("missRanger") >= "2.5.0")      # needed for keep_forests + predict()
# options(ranger.num.threads = parallel::detectCores() - 1)
#
# # Training median per site (observed training values only)
# trMed <- colMedians(Xtr, na.rm = TRUE)
# names(trMed) <- colnames(Xtr)
#
# # Models exist only for sites with NA in training;
# # validation NAs at other sites are pre-filled with the training median (no leakage)
# sitesWithModel <- colnames(Xtr)[colSums(is.na(Xtr)) > 0]
# noModelNA <- setdiff(colnames(Xva)[colSums(is.na(Xva)) > 0], sitesWithModel)
# for (s in noModelNA) Xva[is.na(Xva[, s]), s] <- trMed[s]
# cat(length(noModelNA), "validation sites pre-filled with training median (no imputation model)\n")
#
# set.seed(42)
# missObj <- missRanger::missRanger(as.data.frame(Xtr),
#                                   num.trees    = 100,
#                                   pmm.k        = 0,       # random forest predictions, no predictive mean matching
#                                   maxiter      = 10,
#                                   keep_forests = TRUE,
#                                   data_only    = FALSE,
#                                   seed         = 42,
#                                   verbose      = 1)
#
# XtrImp <- as.matrix(missObj$data)[, colnames(Xtr)]
# XvaImp <- as.matrix(predict(missObj, newdata = as.data.frame(Xva), seed = 42))[, colnames(Xtr)]
#
# stopifnot(!anyNA(XtrImp), !anyNA(XvaImp))
# cat("Imputation done:", sum(is.na(Xtr)), "training and", sum(is.na(Xva)), "validation values imputed\n")
#

#
#################################### (iv) Redundancy: Spearman rho > 0.9 ####################################
corLimit <- 0.9
corMat   <- cor(XtrImp, method = "spearman")
dropIdx  <- findCorrelation(corMat, cutoff = corLimit, exact = FALSE)
selectedSites <- if (length(dropIdx) > 0) colnames(XtrImp)[-dropIdx] else colnames(XtrImp)
filterLog <- addLog(filterLog, "(iv) |rho| > 0.9", ncol(XtrImp), length(selectedSites))
print(filterLog)

#################################### Output: two files ####################################
trainOut <- data.frame(as.data.frame(trainDF)[, otherCols, drop = FALSE],
                       XtrImp[, selectedSites, drop = FALSE] * scaleFactor,
                       check.names = FALSE)
validOut <- data.frame(as.data.frame(validDF)[, otherCols, drop = FALSE],
                       XvaImp[, selectedSites, drop = FALSE] * scaleFactor,
                       check.names = FALSE)

write.csv(trainOut, "Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples_First_training_filtered_imputed.csv",
          row.names = FALSE)
write.csv(validOut, "Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples_First_validation_filtered_imputed.csv",
          row.names = FALSE)

# Documentation for Methods / supplement
write.csv(filterLog,        "PipelineA_filter_log.csv",               row.names = FALSE)
write.csv(missingInfo,      "Filtering_outliers_missing.csv",  row.names = FALSE)
write.csv(rangeSensitivity, "Filtering_range_sensitivity.csv", row.names = FALSE)
write.csv(data.frame(Site = selectedSites, MedianNoNP = medNoNP[selectedSites],
                     MedianNP = medNP[selectedSites], DeltaBeta = deltaBeta[selectedSites]),
          "Filtering_selected_sites.csv", row.names = FALSE)

