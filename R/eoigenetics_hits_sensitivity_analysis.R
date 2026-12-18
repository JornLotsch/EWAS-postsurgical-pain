library(data.table)
library(EpiDISH)
library(matrixTests)
library(ggplot2)
source("/home/joern/Aktuell/HelsinkiEpigeneticcs/08AnalyseProgramme/R/main_HelsinkiEpigenetics.R")



data(centDHSbloodDMC.m)                                  # blood reference panel: 7 leukocyte types
refCpGs <- rownames(centDHSbloodDMC.m)

file <- "Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples.csv"
hdr  <- names(fread(file, nrows = 0))
cpgs <- intersect(refCpGs, hdr)
cat(length(cpgs), "of", length(refCpGs), "reference CpGs available\n")

dfC <- as.data.frame(fread(file, select = c("SUBJECT_ID", "FirstSecond", "NP", cpgs)))

# Same patient set as in the association script
pairTable  <- table(dfC$SUBJECT_ID, dfC$FirstSecond)
okSubjects <- rownames(pairTable)[pairTable[, "first"] == 1 & pairTable[, "second"] == 1]
dfC <- dfC[dfC$SUBJECT_ID %in% okSubjects, ]
dfC <- dfC[order(dfC$FirstSecond, dfC$SUBJECT_ID), ]

# Beta matrix: CpGs x samples, beta scale, missing values replaced by the CpG median
B <- t(as.matrix(dfC[, cpgs]))
if (max(B, na.rm = TRUE) > 1) B <- B / 100
B <- t(apply(B, 1, function(x) { x[is.na(x)] <- median(x, na.rm = TRUE); x }))
colnames(B) <- paste(dfC$SUBJECT_ID, dfC$FirstSecond, sep = "_")

# Reference-based deconvolution (robust partial correlation)
estF <- epidish(beta.m = B, ref.m = centDHSbloodDMC.m[cpgs, ], method = "RPC")$estF
cellDF <- data.frame(SUBJECT_ID = dfC$SUBJECT_ID, Time = dfC$FirstSecond, NP = factor(dfC$NP), estF)
cellTypes <- colnames(estF)

first  <- cellDF[cellDF$Time == "first", ];  first  <- first[order(first$SUBJECT_ID), ]
second <- cellDF[cellDF$Time == "second", ]; second <- second[order(second$SUBJECT_ID), ]
stopifnot(identical(first$SUBJECT_ID, second$SUBJECT_ID))
isNP <- first$NP == levels(first$NP)[2]
cat("Positive class:", levels(first$NP)[2], "\n")

F1 <- as.matrix(first[, cellTypes]); S1 <- as.matrix(second[, cellTypes]); D1 <- S1 - F1

testCells <- function(q, effect, p)
  data.frame(Question = q, CellType = cellTypes, Effect = round(effect, 4), p = signif(p, 3))

cellResults <- rbind(
  testCells("Q1: NP vs no NP, first sample", colMedians(F1[isNP, ]) - colMedians(F1[!isNP, ]),
            col_wilcoxon_twosample(F1[isNP, ], F1[!isNP, ], exact = FALSE)$pvalue),
  testCells("Q2: second vs first sample",    colMedians(D1),
            col_wilcoxon_paired(S1, F1, exact = FALSE)$pvalue),
  testCells("Q3: change, NP vs no NP",       colMedians(D1[isNP, ]) - colMedians(D1[!isNP, ]),
            col_wilcoxon_twosample(D1[isNP, ], D1[!isNP, ], exact = FALSE)$pvalue),
  testCells("Q4: NP vs no NP, second sample", colMedians(S1[isNP, ]) - colMedians(S1[!isNP, ]),
            col_wilcoxon_twosample(S1[isNP, ], S1[!isNP, ], exact = FALSE)$pvalue))
cellResults$FDR <- signif(ave(cellResults$p, cellResults$Question, FUN = function(p) p.adjust(p, "BH")), 3)
print(cellResults)

write.csv(cellDF,      paste0(pfad_o, pfad_r, "CellProportions_EpiDISH.csv"), row.names = FALSE)
write.csv(cellResults, paste0(pfad_o, pfad_r, "CellProportions_tests.csv"),   row.names = FALSE)

# Figure: proportions by cell type, time point, and group
cellLong <- reshape2::melt(cellDF, id.vars = c("SUBJECT_ID", "Time", "NP"),
                           variable.name = "CellType", value.name = "Proportion")
pCells <- ggplot(cellLong, aes(x = Time, y = Proportion, fill = NP)) +
  geom_boxplot(alpha = 0.4, outlier.shape = NA) +
  geom_point(position = position_jitterdodge(jitter.width = 0.15), size = 0.8, alpha = 0.6) +
  facet_wrap(~ CellType, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = ggthemes::colorblind_pal()(8)[2:3]) +
  theme_light() + theme(legend.position = "bottom") +
  labs(title = "Estimated leukocyte proportions",
       subtitle = "Reference-based deconvolution (EpiDISH, robust partial correlation), by sample and neuropathic pain group",
       x = NULL, y = "Estimated proportion", fill = NULL)
print(pCells)
ggsave(paste0(pfad_o, pfad_r, "pCellProportions.svg"), pCells, width = 16, height = 5)


#################################### Top Q2 sites vs. change in cell composition ####################################

q2top    <- read.csv(paste0(pfad_o, pfad_r, "Q2_top_hits_recursive_ABC.csv"))
topSites <- q2top$Site

dfT <- as.data.frame(fread(file, select = c("SUBJECT_ID", "FirstSecond", topSites)))
dfT <- dfT[dfT$SUBJECT_ID %in% okSubjects, ]
tF  <- dfT[dfT$FirstSecond == "first", ];  tF <- tF[order(tF$SUBJECT_ID), ]
tS  <- dfT[dfT$FirstSecond == "second", ]; tS <- tS[order(tS$SUBJECT_ID), ]
stopifnot(identical(tF$SUBJECT_ID, first$SUBJECT_ID), identical(tS$SUBJECT_ID, first$SUBJECT_ID))

Dtop <- as.matrix(tS[, topSites]) - as.matrix(tF[, topSites])     # within-patient change per site

# Cell types with variable change only (eosinophils estimated at 0 are excluded)
cellsVar <- cellTypes[apply(D1, 2, function(x) sd(x, na.rm = TRUE) > 0)]

corTop <- do.call(rbind, lapply(topSites, function(s) do.call(rbind, lapply(cellsVar, function(ct) {
  ok <- complete.cases(Dtop[, s], D1[, ct])
  ct_res <- suppressWarnings(cor.test(Dtop[ok, s], D1[ok, ct], method = "spearman", exact = FALSE))
  data.frame(Site = s, CellType = ct, rho = unname(ct_res$estimate), p = ct_res$p.value, n = sum(ok))
}))))
corTop$FDR <- p.adjust(corTop$p, method = "BH")
corTop$rho <- round(corTop$rho, 3); corTop$p <- signif(corTop$p, 3); corTop$FDR <- signif(corTop$FDR, 3)

# Per site: strongest correlation with any cell type
corMax <- do.call(rbind, lapply(split(corTop, corTop$Site), function(d) d[which.max(abs(d$rho)), ]))
corMax <- merge(q2top[, c("Site", "Effect")], corMax, by = "Site")
corMax <- corMax[order(-abs(corMax$rho)), ]
print(corMax)
cat(sum(abs(corMax$rho) >= 0.5 & corMax$FDR < 0.05), "of", length(topSites),
    "top sites correlate strongly (|rho| >= 0.5, FDR < 0.05) with the change of a cell type\n")

write.csv(corTop, paste0(pfad_o, pfad_r, "Q2_top_sites_vs_cell_change_all.csv"), row.names = FALSE)
write.csv(corMax, paste0(pfad_o, pfad_r, "Q2_top_sites_vs_cell_change_max.csv"), row.names = FALSE)

# Heatmap
pCorTop <- ggplot(corTop, aes(x = CellType, y = factor(Site, levels = rev(corMax$Site)), fill = rho)) +
  geom_tile(color = "white") +
  geom_text(aes(label = ifelse(FDR < 0.05, sprintf("%.2f", rho), "")), size = 3) +
  scale_fill_gradient2(low = "dodgerblue3", mid = "white", high = "chartreuse3", limits = c(-1, 1)) +
  theme_light() +
  labs(title = "Within-patient methylation change vs. change in estimated cell proportions",
       subtitle = "Top sites of Q2 (recursive ABC); Spearman correlation across 63 patients; values shown where FDR < 0.05",
       x = NULL, y = NULL, fill = expression(rho))
print(pCorTop)
ggsave(paste0(pfad_o, pfad_r, "pQ2_top_sites_vs_cell_change.svg"), pCorTop)

