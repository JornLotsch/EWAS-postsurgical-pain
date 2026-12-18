#################################### Libraries ########################################################################

library(data.table)
library(matrixStats)
library(minfi)
library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(missMethyl)

source("/home/joern/Aktuell/HelsinkiEpigeneticcs/08AnalyseProgramme/R/main_HelsinkiEpigenetics.R")

fdrLimit <- 0.05

#################################### Read results ########################################################################

q2 <- read.csv(paste0(pfad_o, pfad_r, "Association_Q2_all_sites.csv"))
names(q2)[names(q2) == "Significant"] <- "Relevant"
q2rel <- q2[q2$Relevant, ]
q2rel <- q2rel[order(q2rel$p), ]

q2top <- read.csv(paste0(pfad_o, pfad_r, "Q2_top_hits_recursive_ABC.csv"))

cat(nrow(q2), "tested sites;", nrow(q2rel), "relevant sites;", nrow(q2top), "top sites\n")

#################################### 1. Annotation ########################################################################

annEPIC <- as.data.frame(getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19))

# Update outdated gene symbols of the manifest via org.Hs.eg.db (official symbol, else unique alias)
allSymbols <- unique(unlist(strsplit(annEPIC$UCSC_RefGene_Name[annEPIC$UCSC_RefGene_Name != ""], ";")))
officialSymbols <- keys(org.Hs.eg.db, keytype = "SYMBOL")
aliasMap <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = setdiff(allSymbols, officialSymbols),
                                                   keytype = "ALIAS", columns = c("ENTREZID", "SYMBOL")))
aliasMap <- aliasMap[!is.na(aliasMap$SYMBOL), ]
aliasUnique <- aliasMap[!duplicated(aliasMap$ALIAS) & !aliasMap$ALIAS %in% aliasMap$ALIAS[duplicated(aliasMap$ALIAS)], ]
symbolMap <- c(setNames(intersect(allSymbols, officialSymbols), intersect(allSymbols, officialSymbols)),
               setNames(aliasUnique$SYMBOL, aliasUnique$ALIAS))
cat(sum(allSymbols %in% officialSymbols), "manifest symbols official;", nrow(aliasUnique),
    "updated via alias;", length(allSymbols) - length(symbolMap), "not resolved (kept as in manifest)\n")

updateSymbols <- function(x) {
  if (is.na(x) || x == "") return("")
  s <- unique(unlist(strsplit(x, ";")))
  s <- ifelse(s %in% names(symbolMap), symbolMap[s], s)
  paste(unique(s), collapse = ";")
}

annotateSites <- function(sites) {
  a <- annEPIC[match(sites, annEPIC$Name), ]
  data.frame(
    Site     = sites,
    CHR      = a$chr,
    Position = a$pos,
    Gene     = vapply(a$UCSC_RefGene_Name, updateSymbols, character(1)),
    Region   = vapply(a$UCSC_RefGene_Group, function(x)
      if (is.na(x) || x == "") "" else paste(unique(unlist(strsplit(x, ";"))), collapse = ";"), character(1)),
    Island   = a$Relation_to_Island,
    row.names = NULL)
}

annTop <- annotateSites(q2top$Site)
annRel <- annotateSites(q2rel$Site)

#################################### 2. Cell-composition association of the relevant sites ########################################################################
# Within-patient change of each relevant site vs. change of estimated cell proportions (EpiDISH output)

cellDF <- read.csv(paste0(pfad_o, pfad_r, "CellProportions_EpiDISH.csv"))
cellTypes <- setdiff(names(cellDF), c("SUBJECT_ID", "Time", "NP"))
cF <- cellDF[cellDF$Time == "first", ];  cF <- cF[order(cF$SUBJECT_ID), ]
cS <- cellDF[cellDF$Time == "second", ]; cS <- cS[order(cS$SUBJECT_ID), ]
Dcell <- as.matrix(cS[, cellTypes]) - as.matrix(cF[, cellTypes])
Dcell <- Dcell[, apply(Dcell, 2, function(x) sd(x, na.rm = TRUE) > 0), drop = FALSE]

file <- "Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples.csv"
dfR <- as.data.frame(fread(file, select = c("SUBJECT_ID", "FirstSecond", q2rel$Site)))
dfR <- dfR[dfR$SUBJECT_ID %in% cF$SUBJECT_ID, ]
rF <- dfR[dfR$FirstSecond == "first", ];  rF <- rF[order(rF$SUBJECT_ID), ]
rS <- dfR[dfR$FirstSecond == "second", ]; rS <- rS[order(rS$SUBJECT_ID), ]
stopifnot(identical(rF$SUBJECT_ID, cF$SUBJECT_ID), identical(rS$SUBJECT_ID, cF$SUBJECT_ID))
Drel <- as.matrix(rS[, q2rel$Site]) - as.matrix(rF[, q2rel$Site])

corRel <- do.call(rbind, lapply(q2rel$Site, function(s) do.call(rbind, lapply(colnames(Dcell), function(ct) {
  ok <- complete.cases(Drel[, s], Dcell[, ct])
  r  <- suppressWarnings(cor.test(Drel[ok, s], Dcell[ok, ct], method = "spearman", exact = FALSE))
  data.frame(Site = s, CellType = ct, rho = unname(r$estimate), p = r$p.value, n = sum(ok))
}))))
corRel$FDR <- p.adjust(corRel$p, method = "BH")

cellAssoc <- do.call(rbind, lapply(split(corRel, corRel$Site), function(d) d[which.max(abs(d$rho)), ]))
cellAssoc$CellAssociated <- abs(cellAssoc$rho) >= 0.5 & cellAssoc$FDR < fdrLimit
names(cellAssoc)[names(cellAssoc) %in% c("CellType", "rho", "p", "n", "FDR")] <-
  c("MaxCellType", "MaxRho", "MaxRho_p", "MaxRho_n", "MaxRho_FDR")
cat(sum(cellAssoc$CellAssociated), "of", nrow(q2rel),
    "relevant sites strongly associated with the change of a cell type (|rho| >= 0.5, FDR < 0.05)\n")

#################################### Tables ########################################################################

tabRel <- merge(merge(q2rel[, c("Site", "MedianFirst", "MedianSecond", "Effect", "p", "FDR")], annRel, by = "Site"),
                cellAssoc, by = "Site")
tabRel$Direction <- ifelse(tabRel$Effect < 0, "decrease", "increase")
tabRel <- tabRel[order(tabRel$p), ]

tabTop <- tabRel[tabRel$Site %in% q2top$Site, ]
tabTop <- tabTop[order(-abs(tabTop$Effect)), ]
print(tabTop[, c("Site", "Gene", "Region", "Island", "Effect", "Direction", "FDR", "MaxCellType", "MaxRho", "CellAssociated")])

write.csv(tabRel, paste0(pfad_o, pfad_r, "Q2_relevant_sites_annotated.csv"), row.names = FALSE)
write.csv(tabTop, paste0(pfad_o, pfad_r, "Q2_top_sites_annotated.csv"),      row.names = FALSE)

#################################### 3. Enrichment (missMethyl::gometh) ########################################################################
# Background: all sites tested in Q2; corrects for number of CpGs per gene and multi-gene CpGs

allCpG <- q2$Site

sigSets <- list(
  All            = tabRel$Site,
  NotCellAssoc   = tabRel$Site[!tabRel$CellAssociated],
  Decrease       = tabRel$Site[tabRel$Direction == "decrease"],
  Increase       = tabRel$Site[tabRel$Direction == "increase"])
sigSets <- sigSets[sapply(sigSets, length) >= 20]           # too few sites give no meaningful enrichment
print(sapply(sigSets, length))

runGometh <- function(sig, collection) {
  res <- gometh(sig.cpg = sig, all.cpg = allCpG, collection = collection,
                array.type = "EPIC", plot.bias = FALSE, sig.genes = TRUE)
  res$Term <- if (collection == "GO") res$TERM else res$Description
  res <- res[order(res$P.DE), ]
  res
}

enrich <- list()
for (set in names(sigSets)) for (coll in c("GO", "KEGG")) {
  key <- paste(set, coll, sep = "_")
  enrich[[key]] <- runGometh(sigSets[[set]], coll)
  write.csv(enrich[[key]], paste0(pfad_o, pfad_r, "Q2_enrichment_", key, ".csv"))
}

enrichSummary <- do.call(rbind, lapply(names(enrich), function(k) {
  r <- enrich[[k]]
  data.frame(Analysis = k, nSites = length(sigSets[[sub("_(GO|KEGG)$", "", k)]]),
             TermsTested = nrow(r), TermsFDR05 = sum(r$FDR < fdrLimit),
             TopTerm = r$Term[1], TopTerm_p = signif(r$P.DE[1], 3), TopTerm_FDR = signif(r$FDR[1], 3))
}))
print(enrichSummary)
write.csv(enrichSummary, paste0(pfad_o, pfad_r, "Q2_enrichment_summary.csv"), row.names = FALSE)

# Significant terms, if any
for (k in names(enrich)) {
  sig <- enrich[[k]][enrich[[k]]$FDR < fdrLimit, ]
  if (nrow(sig) > 0) {
    cat("\n", k, ":\n")
    print(head(sig[, intersect(c("Term", "ONTOLOGY", "N", "DE", "P.DE", "FDR", "SigGenesInSet"), names(sig))], 20))
  }
}


chrTested <- annEPIC$chr[match(q2$Site, annEPIC$Name)]
print(table(chrTested, useNA = "ifany"))
print(annEPIC[annEPIC$Name == "cg02340092", c("Name", "chr", "pos", "UCSC_RefGene_Name")])

# Pipeline A as well
dfA <- names(read.csv("Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples_First_training_filtered_imputed.csv", nrows = 1))
sitesA <- grep("^(cg|ch\\.)", dfA, value = TRUE)
print(table(annEPIC$chr[match(sitesA, annEPIC$Name)], useNA = "ifany"))


#################################### Figure 4: within-patient changes (Q2) ########################################################################
# Append to Annotation_Enrichment_Q2_HelsinkiEpigenetics.R (uses Dcell, Drel, tabTop, corRel from above)

library(ggplot2)
library(cowplot)

cellNames <- c(B = "B cells", NK = "NK cells", CD4T = "CD4+ T cells", CD8T = "CD8+ T cells",
               Mono = "Monocytes", Neutro = "Neutrophils", Eosino = "Eosinophils")

fmtFDR <- function(x) ifelse(x < 0.001, formatC(x, format = "e", digits = 1), formatC(x, format = "f", digits = 3))

# ---------- Panel A: change of estimated cell proportions ----------

cellTests   <- read.csv(paste0(pfad_o, pfad_r, "CellProportions_tests.csv"))
cellTestsQ2 <- cellTests[grepl("^Q2", cellTests$Question) & cellTests$CellType %in% colnames(Dcell), ]

dfA <- do.call(rbind, lapply(colnames(Dcell), function(ct)
  data.frame(CellType = ct, Change = Dcell[, ct])))
orderA <- names(sort(sapply(split(dfA$Change, dfA$CellType), median, na.rm = TRUE)))
dfA$CellLabel <- factor(cellNames[dfA$CellType], levels = cellNames[orderA])

dfA$CellLabel <- factor(unname(cellNames[dfA$CellType]), levels = unname(cellNames[orderA]))

annA <- data.frame(CellLabel = factor(unname(cellNames[cellTestsQ2$CellType]), levels = levels(dfA$CellLabel)),
                   Label = paste0("FDR = ", fmtFDR(cellTestsQ2$FDR)))
Label = paste0("FDR = ", fmtFDR(cellTestsQ2$FDR))

rangeA <- range(dfA$Change, na.rm = TRUE)
annA$x <- rangeA[2] + 0.03 * diff(rangeA)

pA <- ggplot(dfA, aes(x = Change, y = CellLabel)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_violin(fill = "grey80", colour = "cornsilk4", alpha = 0.4, scale = "width") +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", alpha = 0.7) +
  geom_jitter(height = 0.12, width = 0, size = 0.7, alpha = 0.4) +
  geom_text(data = annA, aes(x = x, y = CellLabel, label = Label), hjust = 0, size = 3.2) +
  scale_x_continuous(limits = c(rangeA[1], rangeA[2] + 0.35 * diff(rangeA))) +
  theme_light() +
  labs(title = "Blood cell composition",
       subtitle = "Estimated leukocyte proportions (EpiDISH); FDR of paired Wilcoxon tests",
       x = "Within-patient change of estimated proportion (second − first sample)", y = NULL)

# ---------- Panel B: change of the top CpG sites ----------

topSites <- tabTop$Site

# Cell association, FDR corrected across the top sites x cell types (as reported in the text)
corTop15 <- corRel[corRel$Site %in% topSites, ]
corTop15$FDR15 <- p.adjust(corTop15$p, method = "BH")
corTop15Max <- do.call(rbind, lapply(split(corTop15, corTop15$Site), function(d) d[which.max(abs(d$rho)), ]))

infoB <- merge(tabTop[, c("Site", "Gene", "Effect", "FDR")],
               corTop15Max[, c("Site", "CellType", "rho", "FDR15")], by = "Site")
infoB$CellClass <- ifelse(infoB$FDR15 < 0.05 & abs(infoB$rho) >= 0.5, "strong (|ρ| ≥ 0.5)",
                          ifelse(infoB$FDR15 < 0.05, "moderate", "none"))
infoB$SiteLabel <- ifelse(infoB$Gene == "", infoB$Site,
                          paste0(infoB$Site, " (", gsub(";", ", ", infoB$Gene), ")"))
infoB <- infoB[order(abs(infoB$Effect)), ]                       # largest change at the top

dfB <- do.call(rbind, lapply(infoB$Site, function(s) data.frame(Site = s, Change = Drel[, s])))
dfB <- merge(dfB, infoB[, c("Site", "SiteLabel", "CellClass")], by = "Site")
dfB$SiteLabel <- factor(dfB$SiteLabel, levels = infoB$SiteLabel)
dfB$CellClass <- factor(dfB$CellClass, levels = c("strong (|ρ| ≥ 0.5)", "moderate", "none"))

rangeB <- range(dfB$Change, na.rm = TRUE)
annB <- data.frame(SiteLabel = factor(infoB$SiteLabel, levels = infoB$SiteLabel),
                   x = rangeB[2] + 0.03 * diff(rangeB),
                   Label = paste0("FDR = ", fmtFDR(infoB$FDR), ";  ρ = ", sprintf("%.2f", infoB$rho),
                                  " (", cellNames[infoB$CellType], ")"))

colsClass <- setNames(c("dodgerblue", "lightblue", "grey20"), levels(dfB$CellClass))
colsClass["none"] <- "grey80"

pB <- ggplot(dfB, aes(x = Change, y = SiteLabel)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_violin(aes(fill = CellClass), colour = "grey40", alpha = 0.5, scale = "width") +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", alpha = 0.7) +
  geom_jitter(height = 0.12, width = 0, size = 0.6, alpha = 0.35) +
  geom_text(data = annB, aes(x = x, y = SiteLabel, label = Label), hjust = 0, size = 3) +
  scale_fill_manual(values = colsClass, drop = FALSE) +
  scale_x_continuous(limits = c(rangeB[1], rangeB[2] + 0.75 * diff(rangeB))) +
  theme_light() +
  theme(legend.position = "bottom") +
  labs(title = "CpG sites with the most pronounced changes",
       subtitle = paste0("Selected by recursive ABC analysis among ", nrow(tabRel),
                         " sites with relevant change; FDR across ", format(nrow(q2), big.mark = ","),
                         " sites; ρ: strongest correlation with the change of a cell type"),
       x = "Within-patient change of methylation level (second − first sample)", y = NULL,
       fill = "Association with change in cell composition    ")

# ---------- Assemble ----------

panels <- cowplot::plot_grid(pA, pB, ncol = 1, labels = LETTERS[1:2], rel_heights = c(0.42, 1), align = "v", axis = "lr")

figTitle <- cowplot::ggdraw() +
  cowplot::draw_label("Changes in blood DNA methylation between the first and second sample (Q2)",
                      fontface = "bold", size = 15, x = 0.01, hjust = 0)
figSubtitle <- cowplot::ggdraw() +
  cowplot::draw_label(paste0("Within-patient changes in ", nrow(Dcell),
                             " patients: estimated leukocyte proportions (A) and CpG sites with the most pronounced methylation changes (B)"),
                      size = 11.5, x = 0.01, hjust = 0)

pFigure4 <- cowplot::plot_grid(figTitle, figSubtitle, panels, ncol = 1, rel_heights = c(0.03, 0.025, 1))
print(pFigure4)

ggsave(paste0(pfad_o, pfad_r, "pFigure4_Q2_changes.svg"), pFigure4, width = 13, height = 14)
ggsave(paste0(pfad_o, pfad_r, "pFigure4_Q2_changes.png"), pFigure4, width = 13, height = 14, dpi = 300)
