#################################### Libraries ########################################################################

source(paste0(pfad_o0, "08AnalyseProgramme/R/ProjectionsBiomed_MainFunctions_2.R"))
source("/home/joern/Aktuell/HelsinkiEpigeneticcs/08AnalyseProgramme/R/main_HelsinkiEpigenetics.R")

library(readr)
library(mixOmics)
library(ggplot2)
library(cowplot)
library(pROC)

#################################### Read preprocessed data ########################################################################

dfTraining   <- read_csv("Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples_First_training_filtered_imputed.csv")
dfValidation <- read_csv("Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples_First_validation_filtered_imputed.csv")

siteCols <- grep("^(cg|ch\\.)", names(dfTraining), value = TRUE)          # methylation sites only
chrYsites <- read.csv(paste0(pfad_o, pfad_r, "EPIC_chrY_sites.csv"))$Site
cat(sum(siteCols %in% chrYsites), "chrY sites excluded\n")
siteCols  <- setdiff(siteCols, chrYsites)

stopifnot(identical(siteCols, setdiff(grep("^(cg|ch\\.)", names(dfValidation), value = TRUE), chrYsites)))

# X: methylation sites only. No rescaling needed: PLS-DA standardizes (scale = TRUE)
Xtraining   <- as.matrix(dfTraining[, siteCols])
Xvalidation <- as.matrix(dfValidation[, siteCols])

# Y: one target only
targetVar   <- "NP"                                                       # set to "class" if preferred
Ytraining   <- factor(dfTraining[[targetVar]])
Yvalidation <- factor(dfValidation[[targetVar]], levels = levels(Ytraining))
stopifnot(nlevels(Ytraining) == 2, !anyNA(Yvalidation))
print(table(Ytraining)); print(table(Yvalidation))
posLevel <- levels(Ytraining)[2]                                          # must be the group WITH neuropathic pain
cat("Positive class (neuropathic pain):", posLevel, "\n")

# If both "class" and "NP" exist, they must code the same grouping
if (all(c("class", "NP") %in% names(dfTraining))) print(table(class = dfTraining$class, NP = dfTraining$NP))

# Safety: target must not be contained in X in any coding
stopifnot(all(grepl("^(cg|ch\\.)", colnames(Xtraining))))
maxAbsCorY <- max(abs(cor(Xtraining, as.numeric(Ytraining))), na.rm = TRUE)
cat("Max |r| between any site and the target:", round(maxAbsCorY, 3), "\n")
stopifnot(maxAbsCorY < 0.999)

# Sample labels for plots
idCol <- intersect(c("...1", "X", "SampleID", "Sample_ID"), names(dfTraining))[1]
labTraining   <- if (!is.na(idCol)) as.character(dfTraining[[idCol]])   else as.character(seq_len(nrow(dfTraining)))
labValidation <- if (!is.na(idCol)) as.character(dfValidation[[idCol]]) else paste0("v", seq_len(nrow(dfValidation)))

#################################### Helper functions ########################################################################

balancedAccuracy <- function(pred, truth) {
  mean(sapply(levels(truth), function(l) mean(pred[truth == l] == l)))
}

# Apply a fitted PLS-DA to new data (uses centering/scaling of the training data)
evaluatePLSDA <- function(model, Xnew, Ynew, ncomp = 2) {
  p     <- predict(model, newdata = Xnew, dist = "max.dist")
  cls   <- factor(p$class$max.dist[, ncomp], levels = levels(Ynew))
  score <- p$predict[, posLevel, ncomp]
  list(variates = p$variates[, 1:2],
       class    = cls,
       BA       = balancedAccuracy(cls, Ynew),
       AUC      = as.numeric(pROC::roc(Ynew, score, levels = levels(Ynew), direction = "<", quiet = TRUE)$auc))
}

#################################### 1. PLS-DA fitted on training data ########################################################################

nComp <- 2
plsdaTraining <- mixOmics::plsda(X = Xtraining, Y = Ytraining, ncomp = nComp, scale = TRUE)
scoresTraining <- plsdaTraining$variates$X[, 1:2]
explVar <- round(100 * plsdaTraining$prop_expl_var$X[1:2], 1)

# Resubstitution (training data, for comparison with permuted labels only; not a performance estimate)
resubTraining <- evaluatePLSDA(plsdaTraining, Xtraining, Ytraining, nComp)

#################################### 2. Validation cases projected onto the training model ########################################################################

evalValidation   <- evaluatePLSDA(plsdaTraining, Xvalidation, Yvalidation, nComp)
scoresValidation <- evalValidation$variates
print(table(predicted = evalValidation$class, observed = Yvalidation))

#################################### 3. PLS-DA on training data with permuted class labels ########################################################################
# Labels (Y) are permuted, X is left intact: keeps the correlation structure of the methylation data
# and removes only the link between methylation and class.

set.seed(42)
YtrainingPerm <- factor(sample(as.character(Ytraining)), levels = levels(Ytraining))
plsdaPermuted <- mixOmics::plsda(X = Xtraining, Y = YtrainingPerm, ncomp = nComp, scale = TRUE)
scoresPermuted  <- plsdaPermuted$variates$X[, 1:2]
explVarPermuted <- round(100 * plsdaPermuted$prop_expl_var$X[1:2], 1)
resubPermuted   <- evaluatePLSDA(plsdaPermuted, Xtraining, YtrainingPerm, nComp)

# Null distribution: validation performance of models fitted with permuted labels
nPerm <- 1000
set.seed(42)
permResults <- t(sapply(seq_len(nPerm), function(i) {
  Yp <- factor(sample(as.character(Ytraining)), levels = levels(Ytraining))
  m  <- mixOmics::plsda(X = Xtraining, Y = Yp, ncomp = nComp, scale = TRUE)
  e  <- evaluatePLSDA(m, Xvalidation, Yvalidation, nComp)
  c(BA = e$BA, AUC = e$AUC)
}))

pBA  <- (sum(permResults[, "BA"]  >= evalValidation$BA)  + 1) / (nPerm + 1)
pAUC <- (sum(permResults[, "AUC"] >= evalValidation$AUC) + 1) / (nPerm + 1)

#################################### Results table ########################################################################

PLSDA_results <- data.frame(
  Analysis = c("Training, true labels (resubstitution)",
               "Training, permuted labels (resubstitution)",
               "Validation, projected onto training model",
               "Validation, permuted-label models: median",
               "Validation, permuted-label models: 2.5% quantile",
               "Validation, permuted-label models: 97.5% quantile",
               "Permutation p-value"),
  BalancedAccuracy = round(c(resubTraining$BA, resubPermuted$BA, evalValidation$BA,
                             quantile(permResults[, "BA"], c(0.5, 0.025, 0.975)), pBA), 3),
  AUC = round(c(resubTraining$AUC, resubPermuted$AUC, evalValidation$AUC,
                quantile(permResults[, "AUC"], c(0.5, 0.025, 0.975)), pAUC), 3))
print(PLSDA_results)
cat("Explained X variance, components 1/2 (true labels):", explVar, "%\n")
cat("Explained X variance, components 1/2 (permuted labels):", explVarPermuted, "%\n")

write.csv(PLSDA_results, paste0(pfad_o, pfad_r, "PLSDA_results.csv"), row.names = FALSE)
write.csv(permResults,   paste0(pfad_o, pfad_r, "PLSDA_permutation_null.csv"), row.names = FALSE)

#################################### Figure ########################################################################

myColors <- setNames(ggthemes::colorblind_pal()(8)[2:3], levels(Ytraining))

makeScoreDF <- function(scores, groups, labels) {
  data.frame(x = scores[, 1], y = scores[, 2], group = groups, label = labels)
}
dfA <- makeScoreDF(scoresTraining,   Ytraining,     labTraining)
dfB <- makeScoreDF(scoresValidation, Yvalidation,   labValidation)
dfC <- makeScoreDF(scoresPermuted,   YtrainingPerm, labTraining)

plotScores <- function(dfPoints, dfEllipse, title, subtitle, xlab, ylab, limits = NULL) {
  p <- ggplot() +
    stat_ellipse(data = dfEllipse, aes(x = x, y = y, fill = group, color = group),
                 geom = "polygon", type = "norm", level = 0.95, alpha = 0.1) +
    geom_point(data = dfPoints, aes(x = x, y = y, color = group, shape = group), size = 2.5) +
    ggrepel::geom_text_repel(data = dfPoints, aes(x = x, y = y, color = group, label = label),
                             fontface = 2, size = 3, max.overlaps = Inf, show.legend = FALSE) +
    geom_vline(xintercept = 0, color = "grey20", linetype = "dashed") +
    geom_hline(yintercept = 0, color = "grey20", linetype = "dashed") +
    scale_color_manual(values = myColors) +
    scale_fill_manual(values = myColors) +
    theme_light() +
    theme(legend.position = "inside", legend.position.inside = c(.12, .1),
          legend.background = element_rect(fill = ggplot2::alpha("white", 0.2))) +
    labs(title = title, subtitle = subtitle, x = xlab, y = ylab, color = NULL, fill = NULL, shape = NULL)
  if (!is.null(limits)) p <- p + coord_cartesian(xlim = limits$x, ylim = limits$y)
  p
}

# Panels A and B share the same model and therefore the same axes
limitsAB <- list(x = range(c(dfA$x, dfB$x)), y = range(c(dfA$y, dfB$y)))
xlabTrue <- paste0("Component 1 (", explVar[1], "% of variance)")
ylabTrue <- paste0("Component 2 (", explVar[2], "% of variance)")

pA <- plotScores(dfA, dfA,
                 title = "Training data",
                 subtitle = "PLS-DA fitted with true class labels",
                 xlab = xlabTrue, ylab = ylabTrue, limits = limitsAB)

pB <- plotScores(dfB, dfA,                                # ellipses from training cases
                 title = "Validation data",
                 subtitle = paste0("Projected onto the training model; balanced accuracy = ",
                                   round(evalValidation$BA, 2), ", AUC = ", round(evalValidation$AUC, 2),
                                   " (permutation p = ", signif(pBA, 2), ")"),
                 xlab = xlabTrue, ylab = ylabTrue, limits = limitsAB)

pC <- plotScores(dfC, dfC,
                 title = "Training data, permuted class labels",
                 subtitle = "PLS-DA fitted with randomly permuted labels",
                 xlab = paste0("Component 1 (", explVarPermuted[1], "% of variance)"),
                 ylab = paste0("Component 2 (", explVarPermuted[2], "% of variance)"))

pA_marg <- ggExtra::ggMarginal(pA, type = "densigram", groupColour = TRUE, groupFill = TRUE)
pB_marg <- ggExtra::ggMarginal(pB, type = "densigram", groupColour = TRUE, groupFill = TRUE)
pC_marg <- ggExtra::ggMarginal(pC, type = "densigram", groupColour = TRUE, groupFill = TRUE)

panels <- cowplot::plot_grid(pA_marg, pB_marg, pC_marg, nrow = 1, labels = LETTERS[1:3])

figTitle <- cowplot::ggdraw() +
  cowplot::draw_label("PLS-DA projection of pre-surgery methylation data",
                      fontface = "bold", size = 16, x = 0.01, hjust = 0)
figSubtitle <- cowplot::ggdraw() +
  cowplot::draw_label(paste0("Patients with versus without later neuropathic pain; ",
                             ncol(Xtraining), " CpG sites; training n = ", nrow(Xtraining),
                             ", validation n = ", nrow(Xvalidation)),
                      size = 12, x = 0.01, hjust = 0)

pPLSDA_figure <- cowplot::plot_grid(figTitle, figSubtitle, panels, ncol = 1, rel_heights = c(0.05, 0.04, 1))
print(pPLSDA_figure)

ggsave(filename = paste0(pfad_o, pfad_r, "pPLSDA_training_validation_permuted.svg"),
       plot = pPLSDA_figure, width = 24, height = 9)

# Supplement: null distribution of validation balanced accuracy
pNull <- ggplot(data.frame(BA = permResults[, "BA"]), aes(x = BA)) +
  geom_histogram(binwidth = 1 / (2 * nrow(Xvalidation)), color = "white", fill = "grey60") +
  geom_vline(xintercept = evalValidation$BA, color = "red", linewidth = 1) +
  theme_light() +
  labs(title = "Validation balanced accuracy of PLS-DA models fitted with permuted labels",
       subtitle = paste0(nPerm, " permutations; red line: model fitted with true labels"),
       x = "Balanced accuracy", y = "Count")
print(pNull)
ggsave(filename = paste0(pfad_o, pfad_r, "pPLSDA_permutation_null.svg"), plot = pNull, width = 8, height = 6)
