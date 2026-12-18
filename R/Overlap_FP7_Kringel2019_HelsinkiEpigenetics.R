#################################### Overlap with Kringel et al. 2019 (Clin Epigenetics 11:167) ####################################
# Purpose (Discussion only, no new analysis of the main study):
#   1. Patient overlap between the pyrosequencing study (OPRM1, TLR4, LINE-1; FP7 data) and the present EPIC study.
#   2. EPIC sites annotated to OPRM1 and TLR4: NP vs non-NP in the first (pre-surgery) and second sample.
#   3. Global methylation (mean beta over all sites) as a rough proxy for LINE-1, NP vs non-NP.
#   4. In overlapping patients: agreement between pyrosequencing values and EPIC values.
# Notes:
#   - Phenotypes differ: persistent pain (NRS-based, any pain) in 2019 vs neuropathic pain here.
#   - Pyrosequencing positions (promoter, relative to the start codon) need not coincide with EPIC probes.
#   - EPIC does not measure LINE-1 directly; the mean beta over all sites is only a crude global proxy.
#   - Only aggregated results are written.

#################################### Libraries and settings ########################################################################

library(readxl)
library(minfi)
library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)

fileOld <- "/home/joern/Dokumente/FP7PainEpigenetics/09Originale/FP7_Epigenetics_Complete.xlsx"

# Present study: samples in rows, SUBJECT_ID, time point, NP label and CpG sites (cg...) in columns
dNew <- Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples
colSubject <- "SUBJECT_ID"
colTime    <- "FirstSecond"      # SET: column coding first / second sample
labFirst   <- "first"       # SET: value of colTime for the pre-surgery sample
labSecond  <- "second"      # SET: value of colTime for the post-surgery sample
colGroup   <- "NP"          # SET: column coding NP vs non-NP
stopifnot(all(c(colSubject, colTime, colGroup) %in% names(dNew)))

genesOld <- c("OPRM1", "TLR4")

#################################### 1. Patient overlap ########################################################################

dOld <- as.data.frame(read_excel(fileOld, sheet = "Tabelle1a"))
dOld$PatID <- as.character(dOld$PatID)
dNew[[colSubject]] <- as.character(dNew[[colSubject]])

idsOld <- unique(dOld$PatID)
idsNew <- unique(dNew[[colSubject]])
idsBoth <- intersect(idsOld, idsNew)

grpNew <- unique(dNew[, c(colSubject, colGroup)])
overlapTable <- data.frame(
  Item = c("Patients in Kringel et al. 2019 data file", "Patients in present study", "Patients in both",
           paste0("  of these in group ", names(table(grpNew[grpNew[[colSubject]] %in% idsBoth, colGroup])))),
  n = c(length(idsOld), length(idsNew), length(idsBoth),
        as.vector(table(grpNew[grpNew[[colSubject]] %in% idsBoth, colGroup]))))
print(overlapTable)
cat("Group sizes in the present study:\n"); print(table(grpNew[[colGroup]]))

#################################### 2. EPIC sites in OPRM1 and TLR4 ########################################################################

ann <- as.data.frame(getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19))
annGenes <- strsplit(ann$UCSC_RefGene_Name, ";")
isGene <- sapply(annGenes, function(g) any(g %in% genesOld))
annSel <- ann[isGene, c("Name", "chr", "pos", "UCSC_RefGene_Name", "UCSC_RefGene_Group", "Relation_to_Island")]
annSel$Gene <- sapply(strsplit(annSel$UCSC_RefGene_Name, ";"), function(g) paste(unique(g[g %in% genesOld]), collapse = ";"))
annSel$Region <- sapply(strsplit(annSel$UCSC_RefGene_Group, ";"), function(g) paste(unique(g), collapse = ";"))
annSel$Promoter <- grepl("TSS200|TSS1500|5'UTR|1stExon", annSel$Region)
annSel$InData <- annSel$Name %in% names(dNew)
annSel <- annSel[order(annSel$Gene, annSel$pos), ]
cat(nrow(annSel), "EPIC probes annotated to OPRM1 or TLR4;", sum(annSel$InData), "present in the data;",
    sum(annSel$InData & annSel$Promoter), "of these in promoter regions\n")

first  <- dNew[dNew[[colTime]] == labFirst, ]
second <- dNew[dNew[[colTime]] == labSecond, ]
stopifnot(nrow(first) > 0, nrow(second) > 0)

# Wilcoxon test NP vs non-NP; effect = difference of group medians (second level minus first level of colGroup)
testGroups <- function(x, g) {
  g <- factor(g); ok <- !is.na(x)
  if (sum(ok) < 6 || length(unique(g[ok])) < 2) return(c(med1 = NA, med2 = NA, delta = NA, p = NA))
  m <- tapply(x[ok], g[ok], median)
  c(med1 = m[[1]], med2 = m[[2]], delta = m[[2]] - m[[1]],
    p = wilcox.test(x[ok] ~ g[ok], exact = FALSE)$p.value)
}
# Variability as in pipeline B: 5th-95th percentile range of beta over all samples (< 0.05 = excluded there)
range595 <- function(x) diff(quantile(x, c(0.05, 0.95), na.rm = TRUE))

sitesUse <- annSel$Name[annSel$InData]
resSites <- do.call(rbind, lapply(sitesUse, function(s) {
  r1 <- testGroups(first[[s]], first[[colGroup]])
  r2 <- testGroups(second[[s]], second[[colGroup]])
  data.frame(Site = s, Range5_95 = round(range595(dNew[[s]]), 3),
             First_med_g1 = r1["med1"], First_med_g2 = r1["med2"], First_delta = r1["delta"], First_p = r1["p"],
             Second_med_g1 = r2["med1"], Second_med_g2 = r2["med2"], Second_delta = r2["delta"], Second_p = r2["p"])
}))
resSites$Variable <- resSites$Range5_95 >= 0.05
resSites$First_FDR  <- p.adjust(resSites$First_p, "BH")
resSites$Second_FDR <- p.adjust(resSites$Second_p, "BH")
resSites <- merge(annSel[annSel$InData, c("Name", "Gene", "chr", "pos", "Region", "Relation_to_Island", "Promoter")],
                  resSites, by.x = "Name", by.y = "Site")
resSites <- resSites[order(resSites$Gene, resSites$pos), ]
cat("Group levels (g1, g2):", levels(factor(dNew[[colGroup]])), "\n")
print(resSites[, c("Name", "Gene", "Region", "Range5_95", "First_delta", "First_p", "Second_delta", "Second_p")], digits = 3)
cat("Nominal p < 0.05: first sample", sum(resSites$First_p < 0.05, na.rm = TRUE), "of", nrow(resSites),
    "; second sample", sum(resSites$Second_p < 0.05, na.rm = TRUE), "; FDR < 0.05:",
    sum(resSites$First_FDR < 0.05, na.rm = TRUE), "/", sum(resSites$Second_FDR < 0.05, na.rm = TRUE), "\n")

#################################### 3. Global methylation as rough LINE-1 proxy ########################################################################

cgCols <- grep("^cg", names(dNew), value = TRUE)
dNew$GlobalMeanBeta <- rowMeans(as.matrix(dNew[, cgCols]), na.rm = TRUE)
first  <- dNew[dNew[[colTime]] == labFirst, ]
second <- dNew[dNew[[colTime]] == labSecond, ]
resGlobal <- rbind(First = testGroups(first$GlobalMeanBeta, first[[colGroup]]),
                   Second = testGroups(second$GlobalMeanBeta, second[[colGroup]]))
print(resGlobal, digits = 4)

#################################### 4. Agreement in overlapping patients ########################################################################
# Pyrosequencing values (%) per gene averaged over positions; EPIC beta x 100.
# The time point of the 2019 samples should be checked; both EPIC samples are compared.

pyroGene <- data.frame(PatID = dOld$PatID,
                       OPRM1 = rowMeans(dOld[, grep("^OPRM1_", names(dOld))], na.rm = TRUE),
                       TLR4  = rowMeans(dOld[, grep("^TLR4_",  names(dOld))], na.rm = TRUE),
                       LINE1 = rowMeans(dOld[, grep("^LINE1_", names(dOld))], na.rm = TRUE))

agreement <- NULL
if (length(idsBoth) >= 10) {
  for (tp in c(labFirst, labSecond)) {
    dTp <- dNew[dNew[[colTime]] == tp & dNew[[colSubject]] %in% idsBoth, ]
    m <- merge(pyroGene, dTp, by.x = "PatID", by.y = colSubject)
    pairs <- rbind(data.frame(Pyro = "LINE1", EPIC = "GlobalMeanBeta"),
                   data.frame(Pyro = annSel$Gene[annSel$InData & annSel$Promoter],
                              EPIC = annSel$Name[annSel$InData & annSel$Promoter]))
    pairs <- pairs[pairs$Pyro %in% c("OPRM1", "TLR4", "LINE1"), ]
    agreement <- rbind(agreement, do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) {
      ct <- suppressWarnings(cor.test(m[[pairs$Pyro[i]]], m[[pairs$EPIC[i]]], method = "spearman", exact = FALSE))
      data.frame(TimePoint = tp, Pyro = pairs$Pyro[i], EPIC = pairs$EPIC[i], n = sum(complete.cases(m[[pairs$Pyro[i]]], m[[pairs$EPIC[i]]])),
                 Pyro_median = median(m[[pairs$Pyro[i]]], na.rm = TRUE), EPIC_median_x100 = 100 * median(m[[pairs$EPIC[i]]], na.rm = TRUE),
                 rho = unname(ct$estimate), p = ct$p.value)
    })))
  }
  print(agreement, digits = 3)
} else cat("Fewer than 10 overlapping patients; agreement not assessed.\n")

#################################### Output ########################################################################

write.csv(overlapTable, "Overlap_Kringel2019_patients.csv", row.names = FALSE)
write.csv(resSites,     "Overlap_Kringel2019_OPRM1_TLR4_EPIC_sites.csv", row.names = FALSE)
write.csv(data.frame(TimePoint = rownames(resGlobal), resGlobal), "Overlap_Kringel2019_global_methylation.csv", row.names = FALSE)
if (!is.null(agreement)) write.csv(agreement, "Overlap_Kringel2019_agreement_pyro_EPIC.csv", row.names = FALSE)
