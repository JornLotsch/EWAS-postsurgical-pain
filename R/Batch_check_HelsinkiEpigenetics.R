#################################### Libraries ########################################################################

source("/home/joern/Aktuell/HelsinkiEpigeneticcs/08AnalyseProgramme/R/main_HelsinkiEpigenetics.R")

library(readxl)
library(data.table)
library(matrixStats)
library(ggplot2)

xlsFile  <- "/home/joern/Aktuell/HelsinkiEpigeneticcs/09Originale/BrePainGen-metylaatio/Brepaingen_classification.xlsx"
dataFile <- "Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples.csv"

#################################### 1. Read plate maps ########################################################################
# Layout per plate: "Plate: ..." row, "Barcode: ..." row, header row (1..12), rows A..H

pm <- as.data.frame(read_excel(xlsFile, sheet = "plate maps", col_names = FALSE))
plateRows <- which(grepl("^Plate:", pm[[1]]))

wells <- do.call(rbind, lapply(plateRows, function(r) {
  plate   <- trimws(sub("Plate:", "", pm[r, 1]))
  barcode <- trimws(sub("Barcode:", "", pm[r + 1, 1]))
  block   <- pm[(r + 3):(r + 10), 1:13]
  do.call(rbind, lapply(1:8, function(i)
    data.frame(Plate = plate, Barcode = barcode, Row = as.character(block[i, 1]), Column = 1:12,
               SUBJECT_ID = as.character(unlist(block[i, 2:13])))))
}))
wells <- wells[!is.na(wells$SUBJECT_ID) & wells$SUBJECT_ID != "", ]
wells$PlateShort <- sub(".*_(P[0-9]+)$", "\\1", wells$Plate)
# Assumption: one plate column = one 8-sample EPIC BeadChip (check with the lab)
wells$Chip <- paste(wells$PlateShort, sprintf("C%02d", wells$Column), sep = "_")
cat(nrow(wells), "wells on", length(unique(wells$Plate)), "plates;", length(unique(wells$SUBJECT_ID)), "subjects\n")

#################################### 2. Subjects in the analysis ########################################################################

dfP <- as.data.frame(fread(dataFile, select = c("SUBJECT_ID", "FirstSecond", "NP")))
dfP$SUBJECT_ID <- as.character(dfP$SUBJECT_ID)
pairTable  <- table(dfP$SUBJECT_ID, dfP$FirstSecond)
okSubjects <- rownames(pairTable)[pairTable[, "first"] == 1 & pairTable[, "second"] == 1]
npSubj <- unique(dfP[dfP$SUBJECT_ID %in% okSubjects, c("SUBJECT_ID", "NP")])
stopifnot(!any(duplicated(npSubj$SUBJECT_ID)))
cat(nrow(npSubj), "analyzed subjects\n")

wellsPerSubject <- table(wells$SUBJECT_ID)
cat("Analyzed subjects not on plate maps:", setdiff(npSubj$SUBJECT_ID, wells$SUBJECT_ID), "\n")
cat("Subjects on plate maps not analyzed:", setdiff(names(wellsPerSubject), npSubj$SUBJECT_ID), "\n")
cat("Analyzed subjects with != 2 wells:", names(wellsPerSubject)[wellsPerSubject != 2 & names(wellsPerSubject) %in% npSubj$SUBJECT_ID], "\n")

#################################### 3. Placement of the two samples of each subject ########################################################################

subj <- do.call(rbind, lapply(split(wells, wells$SUBJECT_ID), function(d) data.frame(
  SUBJECT_ID   = d$SUBJECT_ID[1],
  nWells       = nrow(d),
  Plates       = paste(sort(unique(d$PlateShort)), collapse = "+"),
  SamePlate    = length(unique(d$PlateShort)) == 1,
  SameChip     = length(unique(d$Chip)) == 1,
  SameRow      = length(unique(paste(d$PlateShort, d$Row))) == 1)))
subjAn <- merge(subj, npSubj, by = "SUBJECT_ID")
subjAn$PlatePattern <- ifelse(subjAn$SamePlate, paste("both", subjAn$Plates), "split")

cat("\nPlacement of the two samples of the analyzed subjects:\n")
print(table(PlatePattern = subjAn$PlatePattern))
cat("Both samples on the same chip:", sum(subjAn$SameChip), "of", nrow(subjAn), "subjects\n")

#################################### 4. Balance of neuropathic pain across batches ########################################################################

tabPlate <- table(PlatePattern = subjAn$PlatePattern, NP = subjAn$NP)
print(tabPlate)
pPlate <- fisher.test(tabPlate)$p.value

wellsAn <- merge(wells, npSubj, by = "SUBJECT_ID")
tabChip <- table(Chip = wellsAn$Chip, NP = wellsAn$NP)
print(tabChip)
set.seed(42)
pChip <- fisher.test(tabChip, simulate.p.value = TRUE, B = 1e5)$p.value

tabRow <- table(Row = wellsAn$Row, NP = wellsAn$NP)
print(tabRow)
pRow <- fisher.test(tabRow, simulate.p.value = TRUE, B = 1e5)$p.value

batchBalance <- data.frame(
  Comparison = c("NP vs plate placement (subjects)", "NP vs chip (wells)", "NP vs array row (wells)"),
  Fisher_p   = signif(c(pPlate, pChip, pRow), 3))
print(batchBalance)

#################################### 5. Data-driven check: principal components vs plate, time point, NP ########################################################################
# Sample-level plate is known for subjects with both samples on the same plate

q2 <- read.csv(paste0(pfad_o, pfad_r, "Association_Q2_all_sites.csv"))
set.seed(42)
pcaSites <- sample(q2$Site, 20000)                      # random subset of the pipeline B sites (chrY excluded)

dfM <- as.data.frame(fread(dataFile, select = c("SUBJECT_ID", "FirstSecond", "NP", pcaSites)))
dfM$SUBJECT_ID <- as.character(dfM$SUBJECT_ID)
dfM <- dfM[dfM$SUBJECT_ID %in% okSubjects, ]
dfM <- dfM[order(dfM$FirstSecond, dfM$SUBJECT_ID), ]

M <- as.matrix(dfM[, pcaSites])
M <- apply(M, 2, function(x) { x[is.na(x)] <- median(x, na.rm = TRUE); x })
pca <- prcomp(M, center = TRUE, scale. = TRUE)
varExpl <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)[1:10]

pcDF <- data.frame(SUBJECT_ID = dfM$SUBJECT_ID, Time = dfM$FirstSecond, NP = dfM$NP, pca$x[, 1:10])
pcDF$Plate <- subjAn$Plates[match(pcDF$SUBJECT_ID, subjAn$SUBJECT_ID)]
pcDF$Plate[!subjAn$SamePlate[match(pcDF$SUBJECT_ID, subjAn$SUBJECT_ID)]] <- NA   # unknown for split subjects

pcF <- pcDF[pcDF$Time == "first", ];  pcF <- pcF[order(pcF$SUBJECT_ID), ]
pcS <- pcDF[pcDF$Time == "second", ]; pcS <- pcS[order(pcS$SUBJECT_ID), ]

pcAssoc <- do.call(rbind, lapply(paste0("PC", 1:10), function(pc) {
  okP <- !is.na(pcDF$Plate)
  data.frame(
    PC = pc, VarExplained = varExpl[as.numeric(sub("PC", "", pc))],
    p_Plate = if (length(unique(pcDF$Plate[okP])) > 1)
      kruskal.test(pcDF[okP, pc], factor(pcDF$Plate[okP]))$p.value else NA,
    p_Time  = wilcox.test(pcS[, pc], pcF[, pc], paired = TRUE, exact = FALSE)$p.value,
    p_NP    = kruskal.test(pcDF[, pc], factor(pcDF$NP))$p.value)
}))
pcAssoc[, c("p_Plate", "p_Time", "p_NP")] <- signif(pcAssoc[, c("p_Plate", "p_Time", "p_NP")], 3)
print(pcAssoc)

pPCA <- ggplot(pcDF, aes(x = PC1, y = PC2, color = Plate, shape = Time)) +
  geom_point(size = 2, alpha = 0.8) +
  theme_light() +
  labs(title = "Principal components of blood DNA methylation",
       subtitle = paste0("20,000 random sites; plate shown for subjects with both samples on the same plate (NA: split)"),
       x = paste0("PC1 (", varExpl[1], "%)"), y = paste0("PC2 (", varExpl[2], "%)"))
print(pPCA)

#################################### Output ########################################################################

write.csv(wells,        paste0(pfad_o, pfad_r, "Batch_plate_map_long.csv"),       row.names = FALSE)
write.csv(subjAn,       paste0(pfad_o, pfad_r, "Batch_subject_placement.csv"),    row.names = FALSE)
write.csv(batchBalance, paste0(pfad_o, pfad_r, "Batch_balance_tests.csv"),        row.names = FALSE)
write.csv(pcAssoc,      paste0(pfad_o, pfad_r, "Batch_PC_associations.csv"),      row.names = FALSE)
ggsave(paste0(pfad_o, pfad_r, "pBatch_PCA.svg"), pPCA, width = 8, height = 6)


#################################### 6. Sensitivity: Q2 restricted to subjects with both samples on the same plate ####################################

q2rel   <- q2[q2$Significant, ]
samePl  <- subjAn$SUBJECT_ID[subjAn$SamePlate]
dfS <- as.data.frame(fread(dataFile, select = c("SUBJECT_ID", "FirstSecond", q2rel$Site)))
dfS$SUBJECT_ID <- as.character(dfS$SUBJECT_ID)
dfS <- dfS[dfS$SUBJECT_ID %in% samePl, ]
sF <- dfS[dfS$FirstSecond == "first", ];  sF <- sF[order(sF$SUBJECT_ID), ]
sS <- dfS[dfS$FirstSecond == "second", ]; sS <- sS[order(sS$SUBJECT_ID), ]
stopifnot(identical(sF$SUBJECT_ID, sS$SUBJECT_ID))

XF <- as.matrix(sF[, q2rel$Site]); XS <- as.matrix(sS[, q2rel$Site])
if (max(XF, na.rm = TRUE) > 1) { XF <- XF / 100; XS <- XS / 100 }
wS <- matrixTests::col_wilcoxon_paired(XS, XF, exact = FALSE)
effSame <- colMedians(XS - XF, na.rm = TRUE)

sensQ2 <- data.frame(Site = q2rel$Site, EffectAll = q2rel$Effect, EffectSamePlate = effSame,
                     pSamePlate = wS$pvalue)
cat(length(samePl), "subjects with both samples on the same plate\n")
cat("Same direction of change:", sum(sign(sensQ2$EffectAll) == sign(sensQ2$EffectSamePlate)), "of", nrow(sensQ2), "relevant sites\n")
cat("Spearman correlation of effects (all vs same-plate subjects):",
    round(cor(sensQ2$EffectAll, sensQ2$EffectSamePlate, method = "spearman"), 3), "\n")
cat("Nominally significant (p < 0.05) in same-plate subjects:", sum(sensQ2$pSamePlate < 0.05), "of", nrow(sensQ2), "\n")
q2topSites <- read.csv(paste0(pfad_o, pfad_r, "Q2_top_hits_recursive_ABC.csv"))$Site
print(sensQ2[sensQ2$Site %in% q2topSites, ])
write.csv(sensQ2, paste0(pfad_o, pfad_r, "Batch_Q2_same_plate_sensitivity.csv"), row.names = FALSE)
