#################################### Libraries ########################################################################

source("/home/joern/Aktuell/HelsinkiEpigeneticcs/08AnalyseProgramme/R/main_HelsinkiEpigenetics.R")

library(data.table)
library(matrixStats)
library(matrixTests)
library(ggplot2)
library(ggrepel)
library(cowplot)

useRaster <- requireNamespace("ggrastr", quietly = TRUE)   # rasterized points keep the SVG small
if (!useRaster) message("Package 'ggrastr' not installed; volcano points are drawn as vectors (large SVG).")

#################################### Settings ########################################################################

naLimit     <- 0.2     # max fraction missing per site (pooled samples)
rangeLimit  <- 0.05    # 5th-95th percentile range (variability filter)
effectLimit <- 0.05    # effect size threshold for reporting
fdrLimit    <- 0.05
nTopLabel   <- 10

#################################### 0. Data assembly and checks ########################################################################

dfAll <- as.data.frame(fread("Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples.csv"))

siteCols <- grep("^(cg|ch\\.)", names(dfAll), value = TRUE)          # rs probes excluded
chrYsites <- read.csv(paste0(pfad_o, pfad_r, "EPIC_chrY_sites.csv"))$Site
cat(sum(siteCols %in% chrYsites), "chrY sites excluded\n")
siteCols  <- setdiff(siteCols, chrYsites)

cat(nrow(dfAll), "samples,", length(siteCols), "sites\n")

# Patients with exactly one first and one second sample
pairTable <- table(dfAll$SUBJECT_ID, dfAll$FirstSecond)
okSubjects <- rownames(pairTable)[pairTable[, "first"] == 1 & pairTable[, "second"] == 1]
notOK <- setdiff(unique(dfAll$SUBJECT_ID), okSubjects)
if (length(notOK) > 0) cat("Excluded subjects without exactly one first and one second sample:", notOK, "\n")
dfAll <- dfAll[dfAll$SUBJECT_ID %in% okSubjects, ]

# Split into first and second, aligned by SUBJECT_ID
dfFirst  <- dfAll[dfAll$FirstSecond == "first", ]
dfSecond <- dfAll[dfAll$FirstSecond == "second", ]
dfFirst  <- dfFirst[order(dfFirst$SUBJECT_ID), ]
dfSecond <- dfSecond[order(dfSecond$SUBJECT_ID), ]
stopifnot(identical(as.character(dfFirst$SUBJECT_ID), as.character(dfSecond$SUBJECT_ID)))

# NP must be identical in both samples of a patient
stopifnot(!anyNA(dfFirst$NP), !anyNA(dfSecond$NP))
npMismatch <- dfFirst$SUBJECT_ID[dfFirst$NP != dfSecond$NP]
if (length(npMismatch) > 0) stop("NP differs between samples for subjects: ", paste(npMismatch, collapse = ", "))

NP <- factor(dfFirst$NP)
stopifnot(nlevels(NP) == 2)
print(table(NP))
negLevel <- levels(NP)[1]
posLevel <- levels(NP)[2]                                # must be the group WITH neuropathic pain
cat("Patients:", nrow(dfFirst), "; positive class (neuropathic pain):", posLevel, "\n")

patientInfo <- data.frame(SUBJECT_ID = dfFirst$SUBJECT_ID, NP = NP)

# Methylation matrices (patients x sites), beta scale
Xfirst  <- as.matrix(dfFirst[, siteCols])
Xsecond <- as.matrix(dfSecond[, siteCols])
scaleFactor <- if (max(Xfirst, na.rm = TRUE) > 1) 100 else 1
Xfirst  <- Xfirst / scaleFactor
Xsecond <- Xsecond / scaleFactor
rm(dfAll, dfFirst, dfSecond); gc()

#################################### 1. Pipeline B preprocessing (all patients, both samples, no labels) ########################################################################

filterLogB <- data.frame(Step = "Start", Removed = NA, Remaining = ncol(Xfirst))
addLog <- function(log, step, nBefore, nAfter)
  rbind(log, data.frame(Step = step, Removed = nBefore - nAfter, Remaining = nAfter))

# Outliers -> NA, limits from pooled samples
qIQR   <- colQuantiles(rbind(Xfirst, Xsecond), probs = c(0.25, 0.75), na.rm = TRUE)
iqr    <- qIQR[, 2] - qIQR[, 1]
lowLim <- qIQR[, 1] - 3 * iqr
upLim  <- qIQR[, 2] + 3 * iqr
lowLim[!is.na(iqr) & iqr == 0] <- -Inf
upLim[!is.na(iqr) & iqr == 0]  <-  Inf

setOutliersNA <- function(X) {
  out <- sweep(X, 2, lowLim, "<") | sweep(X, 2, upLim, ">")
  out[is.na(out)] <- FALSE
  X[out] <- NA
  attr(X, "nOutliers") <- sum(out)
  X
}
nValues <- 2 * length(Xfirst)
Xfirst  <- setOutliersNA(Xfirst);  nOut1 <- attr(Xfirst, "nOutliers")
Xsecond <- setOutliersNA(Xsecond); nOut2 <- attr(Xsecond, "nOutliers")
outlierPct <- 100 * (nOut1 + nOut2) / nValues
cat(nOut1 + nOut2, "values (", round(outlierPct, 3), "%) set to missing as outliers\n")
rm(qIQR, iqr); gc()

# Missing values (pooled)
naFrac <- (colSums(is.na(Xfirst)) + colSums(is.na(Xsecond))) / (2 * nrow(Xfirst))
keep   <- naFrac <= naLimit
n0 <- ncol(Xfirst)
Xfirst <- Xfirst[, keep, drop = FALSE]; Xsecond <- Xsecond[, keep, drop = FALSE]
filterLogB <- addLog(filterLogB, "(i) >20% missing (incl. outliers)", n0, ncol(Xfirst))

# Variability (pooled)
qR <- colQuantiles(rbind(Xfirst, Xsecond), probs = c(0.05, 0.95), na.rm = TRUE)
rangePooled <- qR[, 2] - qR[, 1]
keep <- rangePooled >= rangeLimit
n0 <- ncol(Xfirst)
Xfirst <- Xfirst[, keep, drop = FALSE]; Xsecond <- Xsecond[, keep, drop = FALSE]
filterLogB <- addLog(filterLogB, "(ii) non-variable (pooled)", n0, ncol(Xfirst))
rm(qR, rangePooled); gc()

missingPctB <- 100 * (sum(is.na(Xfirst)) + sum(is.na(Xsecond))) / (2 * length(Xfirst))
cat("Remaining missing values:", round(missingPctB, 3), "%\n")
print(filterLogB)

#################################### Helper: test results table ########################################################################

makeResults <- function(sites, effect, p, extra = NULL) {
  res <- data.frame(Site = sites, Effect = effect, p = p, FDR = p.adjust(p, method = "BH"))
  if (!is.null(extra)) res <- cbind(res, extra)
  res$Significant <- !is.na(res$FDR) & res$FDR < fdrLimit & abs(res$Effect) >= effectLimit
  res[order(res$p), ]
}

isNP <- NP == posLevel

#################################### 2. Q1: NP vs no NP, first samples ########################################################################

wQ1 <- col_wilcoxon_twosample(Xfirst[isNP, , drop = FALSE], Xfirst[!isNP, , drop = FALSE], exact = FALSE)
medNP_Q1   <- colMedians(Xfirst[isNP, , drop = FALSE],  na.rm = TRUE)
medNoNP_Q1 <- colMedians(Xfirst[!isNP, , drop = FALSE], na.rm = TRUE)
resQ1 <- makeResults(colnames(Xfirst), medNP_Q1 - medNoNP_Q1, wQ1$pvalue,
                     data.frame(MedianNP = medNP_Q1, MedianNoNP = medNoNP_Q1))

#################################### 3. Q2: change second vs first (paired) ########################################################################

Dchange <- Xsecond - Xfirst
wQ2 <- col_wilcoxon_paired(Xsecond, Xfirst)
resQ2 <- makeResults(colnames(Xfirst), colMedians(Dchange, na.rm = TRUE), wQ2$pvalue,
                     data.frame(MedianFirst  = colMedians(Xfirst,  na.rm = TRUE),
                                MedianSecond = colMedians(Xsecond, na.rm = TRUE),
                                nPairs       = colSums(!is.na(Dchange))))

#################################### 4. Q3: change, NP vs no NP ########################################################################

# Additional variability filter on the differences: identical change in all patients cannot differ between groups
qD <- colQuantiles(Dchange, probs = c(0.05, 0.95), na.rm = TRUE)
keepD <- (qD[, 2] - qD[, 1]) >= rangeLimit
DchangeQ3 <- Dchange[, keepD, drop = FALSE]
filterLogQ3 <- data.frame(Step = "(Q3) non-variable change", Removed = sum(!keepD), Remaining = sum(keepD))
rm(qD); gc()

wQ3 <- col_wilcoxon_twosample(DchangeQ3[isNP, , drop = FALSE], DchangeQ3[!isNP, , drop = FALSE], exact = FALSE)
medNP_Q3   <- colMedians(DchangeQ3[isNP, , drop = FALSE],  na.rm = TRUE)
medNoNP_Q3 <- colMedians(DchangeQ3[!isNP, , drop = FALSE], na.rm = TRUE)
resQ3 <- makeResults(colnames(DchangeQ3), medNP_Q3 - medNoNP_Q3, wQ3$pvalue,
                     data.frame(MedianChangeNP = medNP_Q3, MedianChangeNoNP = medNoNP_Q3))

#################################### 5. Q4: NP vs no NP, second samples ########################################################################

wQ4 <- col_wilcoxon_twosample(Xsecond[isNP, , drop = FALSE], Xsecond[!isNP, , drop = FALSE], exact = FALSE)
medNP_Q4   <- colMedians(Xsecond[isNP, , drop = FALSE],  na.rm = TRUE)
medNoNP_Q4 <- colMedians(Xsecond[!isNP, , drop = FALSE], na.rm = TRUE)
resQ4 <- makeResults(colnames(Xsecond), medNP_Q4 - medNoNP_Q4, wQ4$pvalue,
                     data.frame(MedianNP = medNP_Q4, MedianNoNP = medNoNP_Q4))

#################################### Summary and tables ########################################################################

resList <- list(Q1 = resQ1, Q2 = resQ2, Q3 = resQ3, Q4 = resQ4)

summaryQ <- data.frame(
  Question     = c("Q1: NP vs no NP, first sample", "Q2: second vs first sample (paired)",
                   "Q3: change, NP vs no NP", "Q4: NP vs no NP, second sample"),
  SitesTested  = sapply(resList, nrow),
  Nominal_p05  = sapply(resList, function(r) sum(r$p < 0.05, na.rm = TRUE)),
  FDR05        = sapply(resList, function(r) sum(r$FDR < fdrLimit, na.rm = TRUE)),
  FDR05_Effect = sapply(resList, function(r) sum(r$Significant)),
  Min_p        = sapply(resList, function(r) signif(min(r$p, na.rm = TRUE), 3)),
  Min_FDR      = sapply(resList, function(r) signif(min(r$FDR, na.rm = TRUE), 3)))
print(summaryQ)

topHits <- do.call(rbind, lapply(names(resList), function(q) {
  r <- head(resList[[q]], nTopLabel)
  data.frame(Question = q, Site = r$Site, Effect = round(r$Effect, 4),
             p = signif(r$p, 3), FDR = signif(r$FDR, 3), Significant = r$Significant)
}))
print(topHits)

write.csv(filterLogB,  paste0(pfad_o, pfad_r, "PipelineB_filter_log.csv"), row.names = FALSE)
write.csv(rbind(filterLogB, filterLogQ3), paste0(pfad_o, pfad_r, "PipelineB_filter_log_incl_Q3.csv"), row.names = FALSE)
write.csv(data.frame(OutliersPct = outlierPct, MissingPctAfterFiltering = missingPctB),
          paste0(pfad_o, pfad_r, "PipelineB_outliers_missing.csv"), row.names = FALSE)
write.csv(summaryQ, paste0(pfad_o, pfad_r, "Association_Q1_Q4_summary.csv"), row.names = FALSE)
write.csv(topHits,  paste0(pfad_o, pfad_r, "Association_Q1_Q4_top_hits.csv"), row.names = FALSE)
for (q in names(resList))
  fwrite(resList[[q]], paste0(pfad_o, pfad_r, "Association_", q, "_all_sites.csv"))

#################################### Prepare table of relevant sites before-after ########################################################################

q2 <- read.csv(paste0(pfad_o, pfad_r, "Association_Q2_all_sites.csv"))
names(q2)[names(q2) == "Significant"] <- "Relevant"

q2rel <- q2[q2$Relevant, ]
q2rel <- q2rel[order(q2rel$p), ]
cat(nrow(q2rel), "relevant sites;", sum(q2rel$Effect < 0), "decreasing,", sum(q2rel$Effect > 0), "increasing\n")

table(q2rel$Effect<0)

# Absolute effects, named by site
absEffect <- setNames(abs(q2rel$Effect), q2rel$Site)

# Check distribution of absolute effects
plot(density(absEffect))
check_distribution_before_cABC(absEffect)

# Uniformity check: Kolmogorov-Smirnov test against a uniform distribution over the observed range
uniformP <- function(x) suppressWarnings(ks.test(x, "punif", min(x), max(x))$p.value)

current <- absEffect
abcLog <- data.frame(Iteration = 0, nSites = length(current),
                     MinAbsEffect = min(current), MaxAbsEffect = max(current),
                     KS_uniform_p = uniformP(current))

repeat {
  if (tail(abcLog$KS_uniform_p, 1) > 0.05 || length(current) < 10) break   # uniform, or too few sites to test
  abc  <- ABCanalysis::ABCanalysis(current, PlotIt = FALSE)
  setA <- current[names(abc$Aind)]
  if (length(setA) == length(current) || length(setA) < 3) break          # no further reduction possible
  current <- setA
  abcLog <- rbind(abcLog, data.frame(Iteration = nrow(abcLog), nSites = length(current),
                                     MinAbsEffect = min(current), MaxAbsEffect = max(current),
                                     KS_uniform_p = uniformP(current)))
}
print(abcLog)

# Final top hits
q2top <- q2rel[q2rel$Site %in% names(current), c("Site", "MedianFirst", "MedianSecond", "Effect", "p", "FDR")]
q2top <- q2top[order(-abs(q2top$Effect)), ]

eff_direction <- q2[match(q2top$Site, q2$Site), ]
q2top$Direction <- ifelse(eff_direction$Effect<0, "decreasing", "increasing")
q2top <- q2top[,c("Site", "MedianFirst", "MedianSecond", "Effect", "Direction", "p", "FDR")]

print(q2top)

write.csv(abcLog, paste0(pfad_o, pfad_r, "Q2_recursive_ABC_log.csv"), row.names = FALSE)
write.csv(q2top,  paste0(pfad_o, pfad_r, "Q2_top_hits_recursive_ABC.csv"), row.names = FALSE)



#################################### Volcano plots ########################################################################

plotVolcano <- function(res, title, subtitle, xlab) {
  res <- res[!is.na(res$p), ]
  res$logP <- -log10(res$p)
  res$Class <- ifelse(res$Significant, "FDR < 0.05 and |effect| ≥ 0.05", "not significant")
  top <- head(res, nTopLabel)

  pointLayer <- geom_point(data = res, aes(x = Effect, y = logP, color = Class), size = 0.4, alpha = 0.5)
  if (useRaster) pointLayer <- ggrastr::rasterise(pointLayer, dpi = 300)

  p <- ggplot() +
    pointLayer +
    geom_point(data = top, aes(x = Effect, y = logP), shape = 21, size = 2, fill = "gold", color = "black") +
    ggrepel::geom_text_repel(data = top, aes(x = Effect, y = logP, label = Site),
                             size = 2.8, max.overlaps = Inf, min.segment.length = 0) +
    geom_vline(xintercept = c(-effectLimit, effectLimit), linetype = "dashed", color = "grey40") +
    scale_color_manual(values = c("not significant" = "grey70",
                                  "FDR < 0.05 and |effect| ≥ 0.05" = "dodgerblue3")) +
    theme_light() +
    theme(legend.position = "bottom") +
    labs(title = title, subtitle = subtitle, x = xlab, y = expression(-log[10](p)), color = NULL)

  if (any(res$FDR < fdrLimit, na.rm = TRUE)) {
    pLim <- max(res$p[res$FDR < fdrLimit], na.rm = TRUE)
    p <- p + geom_hline(yintercept = -log10(pLim), linetype = "dashed", color = "salmon")
  }
  p
}

subVolcano <- function(res) {
  paste0(nrow(res), " sites; ", sum(res$FDR < fdrLimit, na.rm = TRUE), " with FDR < 0.05, ",
         sum(res$Significant), " also |effect| ≥ 0.05; top ", nTopLabel, " by p labeled")
}

pQ1 <- plotVolcano(resQ1, "Pre-surgery: neuropathic pain vs no neuropathic pain", subVolcano(resQ1),
                   "Difference in median methylation (NP − no NP)")
pQ2 <- plotVolcano(resQ2, "Change between first and second sample (paired)", subVolcano(resQ2),
                   "Median within-patient change (second − first)")
pQ3 <- plotVolcano(resQ3, "Change: neuropathic pain vs no neuropathic pain", subVolcano(resQ3),
                   "Difference in median change (NP − no NP)")
pQ4 <- plotVolcano(resQ4, "Second sample: neuropathic pain vs no neuropathic pain", subVolcano(resQ4),
                   "Difference in median methylation (NP − no NP)")

panels <- cowplot::plot_grid(pQ1, pQ2, pQ3, pQ4, ncol = 2, labels = LETTERS[1:4])

figTitle <- cowplot::ggdraw() +
  cowplot::draw_label("Site-wise comparisons of blood DNA methylation",
                      fontface = "bold", size = 16, x = 0.01, hjust = 0)
figSubtitle <- cowplot::ggdraw() +
  cowplot::draw_label(paste0(nrow(Xfirst), " patients (", sum(isNP), " with, ", sum(!isNP),
                             " without neuropathic pain); Wilcoxon tests, Benjamini-Hochberg FDR; ",
                             "dashed lines: |effect| = 0.05 and FDR = 0.05"),
                      size = 12, x = 0.01, hjust = 0)

pVolcano_figure <- cowplot::plot_grid(figTitle, figSubtitle, panels, ncol = 1, rel_heights = c(0.04, 0.03, 1))
print(pVolcano_figure)

ggsave(filename = paste0(pfad_o, pfad_r, "pVolcano_Q1_Q4.svg"), plot = pVolcano_figure, width = 16, height = 16)
ggsave(filename = paste0(pfad_o, pfad_r, "pVolcano_Q1_Q4.png"), plot = pVolcano_figure, width = 16, height = 16, dpi = 300)
