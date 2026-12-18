#################################### Libraries ########################################################################

source("/home/joern/Aktuell/HelsinkiEpigeneticcs/08AnalyseProgramme/R/main_HelsinkiEpigenetics.R")

library(readr)
library(caret)
library(randomForest)
library(Boruta)
library(cABCanalysis)
library(pROC)
library(matrixStats)
library(ggplot2)
library(cowplot)
library(pbmcapply)

#################################### Settings ########################################################################

seed        <- 42
nBoruta     <- 100        # stability selection runs
subsampleP  <- 0.67       # training fraction per Boruta / resampling run
nPerm       <- 1000       # label permutations (reduced to 200 if fallback to all sites)
nResample   <- 1000       # resampling runs
ntreeRF     <- 500
nCores      <- 1# max(1, floor((parallel::detectCores() - 1) / 3))

#################################### Read preprocessed data (pipeline A) ########################################################################

dfTraining   <- read_csv("Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples_First_training_filtered_imputed.csv")
dfValidation <- read_csv("Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples_First_validation_filtered_imputed.csv")

siteCols <- grep("^(cg|ch\\.)", names(dfTraining), value = TRUE)
chrYsites <- read.csv(paste0(pfad_o, pfad_r, "EPIC_chrY_sites.csv"))$Site
cat(sum(siteCols %in% chrYsites), "chrY sites excluded\n")
siteCols  <- setdiff(siteCols, chrYsites)

stopifnot(identical(siteCols, setdiff(grep("^(cg|ch\\.)", names(dfValidation), value = TRUE), chrYsites)))

Xtraining   <- as.data.frame(dfTraining[, siteCols])
Xvalidation <- as.data.frame(dfValidation[, siteCols])

targetVar   <- "NP"
Ytraining   <- factor(dfTraining[[targetVar]])
Yvalidation <- factor(dfValidation[[targetVar]], levels = levels(Ytraining))
stopifnot(nlevels(Ytraining) == 2, !anyNA(Yvalidation))
negLevel <- levels(Ytraining)[1]
posLevel <- levels(Ytraining)[2]                     # must be the group WITH neuropathic pain
cat("Positive class (neuropathic pain):", posLevel, "\n")
print(table(Ytraining)); print(table(Yvalidation))

# Safety: target must not be contained in X in any coding
maxAbsCorY <- max(abs(cor(as.matrix(Xtraining), as.numeric(Ytraining))), na.rm = TRUE)
cat("Max |r| between any site and the target:", round(maxAbsCorY, 3), "\n")
stopifnot(maxAbsCorY < 0.999)
cat(ncol(Xtraining), "sites,", nrow(Xtraining), "training and", nrow(Xvalidation), "validation patients\n")

#################################### Helper functions ########################################################################

balancedAccuracy <- function(pred, truth) {
  mean(sapply(levels(truth), function(l) mean(pred[truth == l] == l)))
}

aucPos <- function(truth, probPos) {
  as.numeric(pROC::roc(truth, probPos, levels = c(negLevel, posLevel), direction = "<", quiet = TRUE)$auc)
}

fitPredictRF <- function(X, Y, Xnew, Ynew, mtry) {
  rf   <- randomForest::randomForest(x = X, y = Y, mtry = mtry, ntree = ntreeRF)
  prob <- predict(rf, newdata = Xnew, type = "prob")[, posLevel]
  cls  <- factor(predict(rf, newdata = Xnew), levels = levels(Ynew))
  c(BA = balancedAccuracy(cls, Ynew), AUC = aucPos(Ynew, prob))
}

quantiles_95 <- function(x) {
  r <- quantile(x, probs = c(0.025, 0.25, 0.5, 0.75, 0.975))
  names(r) <- c("ymin", "lower", "middle", "upper", "ymax")
  r
}

#################################### 1. Boruta stability selection (training data only) ########################################################################

BorutaRuns <- pbmclapply(seq_len(nBoruta), function(i) {
  set.seed(seed + i)
  idx <- caret::createDataPartition(Ytraining, p = subsampleP, list = FALSE)
  b <- Boruta::Boruta(x = Xtraining[idx, , drop = FALSE], y = Ytraining[idx],
                      pValue = 0.05, mcAdj = FALSE, maxRuns = 200, doTrace = 0,
                      num.threads = 1)
  Boruta::getSelectedAttributes(b, withTentative = FALSE)
}, mc.cores = nCores, mc.set.seed = FALSE)

failedBoruta <- sapply(BorutaRuns, function(r) inherits(r, "try-error"))
if (any(failedBoruta)) stop("Boruta failed in run(s): ", paste(which(failedBoruta), collapse = ", "))

selectionFrequency <- setNames(rep(0, ncol(Xtraining)), siteCols)
selTable <- table(unlist(BorutaRuns))
selectionFrequency[names(selTable)] <- as.numeric(selTable)
nSelectedOnce <- sum(selectionFrequency > 0)
cat(nSelectedOnce, "sites confirmed in at least one of", nBoruta, "Boruta runs\n")

# ABC analysis on selection frequencies (cABCanalysis uses positive values only)
check_distribution_before_cABC(selectionFrequency)
if (nSelectedOnce >= 3) {
  ABCres <- ABCanalysis::ABCanalysis(selectionFrequency)
  setA   <- names(ABCres$Aind)
} else {
  setA <- character(0)
}

# Fallback: no stable selection -> RF on all sites
fallbackAllSites <- length(setA) == 0
if (fallbackAllSites) {
  cat("No stable Boruta selection; RF is run on all sites (fallback)\n")
  featuresRF <- siteCols
  nPerm <- min(nPerm, 200)
} else {
  featuresRF <- setA
  cat(length(setA), "sites in ABC set A:", paste(setA, collapse = ", "), "\n")
}

write.csv(data.frame(Site = siteCols, SelectionFrequency = selectionFrequency, InSetA = siteCols %in% setA)[
  order(-selectionFrequency), ], paste0(pfad_o, pfad_r, "Boruta_selection_frequencies.csv"), row.names = FALSE)

#################################### 2. RF tuning (CV within training) ########################################################################

XtrRF <- Xtraining[, featuresRF, drop = FALSE]
XvaRF <- Xvalidation[, featuresRF, drop = FALSE]

p <- ncol(XtrRF)
mtryGrid <- sort(unique(pmin(p, pmax(1, round(c(0.5, 1, 2) * sqrt(p))))))

set.seed(seed)
rfTuned <- caret::train(x = XtrRF, y = Ytraining, method = "rf", ntree = ntreeRF,
                        metric = "Accuracy",
                        tuneGrid = data.frame(mtry = mtryGrid),
                        trControl = caret::trainControl(method = "repeatedcv", number = 5, repeats = 10))
mtryBest <- rfTuned$bestTune$mtry
cat("Tuned mtry:", mtryBest, "\n")

#################################### 3. Final RF: full training -> single validation ########################################################################

set.seed(seed)
rfFinal <- randomForest::randomForest(x = XtrRF, y = Ytraining, mtry = mtryBest, ntree = ntreeRF, importance = TRUE)
probValidation  <- predict(rfFinal, newdata = XvaRF, type = "prob")[, posLevel]
classValidation <- factor(predict(rfFinal, newdata = XvaRF), levels = levels(Yvalidation))
print(table(predicted = classValidation, observed = Yvalidation))

BA_validation  <- balancedAccuracy(classValidation, Yvalidation)
AUC_validation <- aucPos(Yvalidation, probValidation)
cat("Validation: balanced accuracy =", round(BA_validation, 3), ", AUC =", round(AUC_validation, 3), "\n")

#################################### 4. Permutation control (labels permuted, selection fixed) ########################################################################

permRuns <- pbmclapply(seq_len(nPerm), function(i) {
  set.seed(seed + 10000 + i)
  Yp <- factor(sample(as.character(Ytraining)), levels = levels(Ytraining))
  fitPredictRF(XtrRF, Yp, XvaRF, Yvalidation, mtryBest)
}, mc.cores = nCores, mc.set.seed = FALSE)
permResults <- do.call(rbind, permRuns)

pBA  <- (sum(permResults[, "BA"]  >= BA_validation)  + 1) / (nPerm + 1)
pAUC <- (sum(permResults[, "AUC"] >= AUC_validation) + 1) / (nPerm + 1)

#################################### 5. Resampling (training subsamples -> full validation) ########################################################################

resampleRuns <- pbmclapply(seq_len(nResample), function(i) {
  set.seed(seed + 20000 + i)
  idx <- caret::createDataPartition(Ytraining, p = subsampleP, list = FALSE)
  fitPredictRF(XtrRF[idx, , drop = FALSE], Ytraining[idx], XvaRF, Yvalidation, mtryBest)
}, mc.cores = nCores, mc.set.seed = FALSE)
resampleResults <- do.call(rbind, resampleRuns)

#################################### Results table ########################################################################

q3 <- function(x) quantile(x, c(0.5, 0.025, 0.975))

RF_results <- data.frame(
  Analysis = c("Validation, final RF (single evaluation)",
               "Resampling (true labels): median", "Resampling: 2.5% quantile", "Resampling: 97.5% quantile",
               "Permuted labels: median", "Permuted labels: 2.5% quantile", "Permuted labels: 97.5% quantile",
               "Permutation p-value"),
  BalancedAccuracy = round(c(BA_validation, q3(resampleResults[, "BA"]), q3(permResults[, "BA"]), pBA), 3),
  AUC              = round(c(AUC_validation, q3(resampleResults[, "AUC"]), q3(permResults[, "AUC"]), pAUC), 3))
print(RF_results)

RF_info <- data.frame(
  Item  = c("Sites entering Boruta", "Sites confirmed in >= 1 Boruta run", "Sites in ABC set A",
            "Fallback to all sites", "Features used by RF", "Tuned mtry", "ntree", "Permutations", "Resampling runs"),
  Value = c(ncol(Xtraining), nSelectedOnce, length(setA), fallbackAllSites, length(featuresRF),
            mtryBest, ntreeRF, nPerm, nResample))
print(RF_info)

write.csv(RF_results,      paste0(pfad_o, pfad_r, "RF_results.csv"),             row.names = FALSE)
write.csv(RF_info,         paste0(pfad_o, pfad_r, "RF_info.csv"),                row.names = FALSE)
write.csv(permResults,     paste0(pfad_o, pfad_r, "RF_permutation_null.csv"),    row.names = FALSE)
write.csv(resampleResults, paste0(pfad_o, pfad_r, "RF_resampling.csv"),          row.names = FALSE)

#################################### Figure ########################################################################

# Panel A: Boruta selection frequencies (top sites)
dfFreq <- data.frame(Site = names(selectionFrequency), Frequency = 100 * selectionFrequency / nBoruta,
                     SetA = names(selectionFrequency) %in% setA)
dfFreq <- dfFreq[dfFreq$Frequency > 0, ]
dfFreq <- head(dfFreq[order(-dfFreq$Frequency), ], 50)

pA <- ggplot(dfFreq, aes(x = Frequency, y = reorder(Site, Frequency), fill = SetA)) +
  geom_col(color = "cornsilk4", alpha = 0.6) +
  scale_fill_manual(values = c(`FALSE` = "cornsilk3", `TRUE` = "dodgerblue"),
                    labels = c(`FALSE` = "not selected", `TRUE` = "ABC set A")) +
  theme_light() +
  theme(legend.position = "inside", legend.position.inside = c(.8, .1),
        axis.text.y = element_text(size = 7)) +
  labs(title = "Boruta stability selection",
       subtitle = paste0(nSelectedOnce, " of ", ncol(Xtraining), " sites confirmed at least once in ",
                         nBoruta, " runs; ", length(setA), " in ABC set A",
                         if (nrow(dfFreq) == 50) "; top 50 shown" else ""),
       x = "Selection frequency (% of runs)", y = NULL, fill = NULL)

# Panel B: performance
dfPerf <- rbind(
  data.frame(Type = "Resampling, true labels", Measure = "Balanced accuracy", value = resampleResults[, "BA"]),
  data.frame(Type = "Resampling, true labels", Measure = "ROC AUC",           value = resampleResults[, "AUC"]),
  data.frame(Type = "Permuted labels",         Measure = "Balanced accuracy", value = permResults[, "BA"]),
  data.frame(Type = "Permuted labels",         Measure = "ROC AUC",           value = permResults[, "AUC"]))
dfPerf$Type <- factor(dfPerf$Type, levels = c("Resampling, true labels", "Permuted labels"))
dfSingle <- data.frame(Measure = c("Balanced accuracy", "ROC AUC"),
                       value = c(BA_validation, AUC_validation),
                       Type = factor("Resampling, true labels", levels = levels(dfPerf$Type)))

pB <- ggplot(dfPerf, aes(x = value, y = Type, fill = Type, color = Type)) +
  stat_summary(fun.data = quantiles_95, geom = "boxplot", alpha = 0.2, width = 0.5,
               orientation = "y") +
  geom_point(data = dfSingle, aes(x = value, y = Type), inherit.aes = FALSE,
             shape = 23, size = 4, fill = "red", color = "black") +
  geom_vline(xintercept = 0.5, linetype = "dashed", colour = "salmon") +
  facet_wrap(~ Measure, ncol = 1, strip.position = "left") +
  scale_fill_manual(values= c("dodgerblue", "chartreuse2"), ggplot2::alpha(0.7)) +
                      scale_color_manual(values= c("dodgerblue", "chartreuse3")) +
  coord_cartesian(xlim = c(0, 1)) +
  theme_light() +
  theme(legend.position = "none",
        strip.background = element_rect(fill = "aliceblue"), strip.text = element_text(colour = "black")) +
  labs(title = "Random forest classification of validation patients",
       subtitle = paste0("Red diamond: final model (balanced accuracy = ", round(BA_validation, 2),
                         ", AUC = ", round(AUC_validation, 2), ", permutation p = ", signif(pBA, 2),
                         "); boxes: 2.5/25/50/75/97.5% quantiles"),
       x = "Value", y = NULL)

panels <- cowplot::plot_grid(pA, pB, nrow = 1, labels = LETTERS[1:2], rel_widths = c(1, 1.2))

figTitle <- cowplot::ggdraw() +
  cowplot::draw_label("Prediction of neuropathic pain from pre-surgery methylation: Boruta feature selection and random forest",
                      fontface = "bold", size = 15, x = 0.01, hjust = 0)
figSubtitle <- cowplot::ggdraw() +
  cowplot::draw_label(paste0(if (fallbackAllSites) "All sites (no stable Boruta selection)" else paste0(length(setA), " selected sites"),
                             "; training n = ", nrow(Xtraining), ", validation n = ", nrow(Xvalidation),
                             "; ", nPerm, " label permutations, ", nResample, " resampling runs"),
                      size = 12, x = 0.01, hjust = 0)

pRF_figure <- cowplot::plot_grid(figTitle, figSubtitle, panels, ncol = 1, rel_heights = c(0.05, 0.04, 1))
print(pRF_figure)

ggsave(filename = paste0(pfad_o, pfad_r, "pBoruta_RF.svg"), plot = pRF_figure, width = 18, height = 10)

bf <- read.csv(paste0(pfad_o, pfad_r, "Boruta_selection_frequencies.csv"))
c(max = max(bf$SelectionFrequency), n50 = sum(bf$SelectionFrequency > 50),
  n20 = sum(bf$SelectionFrequency >= 20), minA = min(bf$SelectionFrequency[bf$InSetA]))
