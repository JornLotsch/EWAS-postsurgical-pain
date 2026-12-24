#################################### Gene-term heatmap of the Q2 enrichment ####################################
# All FDR-significant GO terms and KEGG pathways of the relevant perioperative change sites (Q2, "All" set),
# with all contributing genes (missMethyl::gometh, SigGenesInSet). Tiles: direction of the methylation change
# of the gene's relevant sites; top row: association of these sites with estimated cell-composition changes.
# Input: outputs of Annotation_Enrichment_Q2_HelsinkiEpigenetics.R (aggregated, no individual-level data).

#################################### Libraries ########################################################################

source("/home/joern/Aktuell/HelsinkiEpigeneticcs/08AnalyseProgramme/R/main_HelsinkiEpigenetics.R")

library(ggplot2)

fdrLimit <- 0.05

#################################### Read enrichment results ########################################################################

readSig <- function(f, coll) {
  r <- read.csv(paste0(pfad_o, pfad_r, f), check.names = FALSE, stringsAsFactors = FALSE)
  names(r)[1] <- "ID"                                     # row names written by write.csv (GO / KEGG IDs)
  r <- r[r$FDR < fdrLimit, ]
  if (nrow(r) == 0) return(NULL)
  data.frame(ID = r$ID, Collection = if (coll == "GO") paste("GO", r$ONTOLOGY) else "KEGG",
             Term = r$Term, N = r$N, DE = r$DE, FDR = r$FDR, Genes = r$SigGenesInSet, stringsAsFactors = FALSE)
}
terms <- rbind(readSig("Q2_enrichment_All_GO.csv", "GO"), readSig("Q2_enrichment_All_KEGG.csv", "KEGG"))
cat(nrow(terms), "FDR-significant terms:\n"); print(table(terms$Collection))

long <- do.call(rbind, lapply(seq_len(nrow(terms)), function(i)
  data.frame(ID = terms$ID[i], Gene = unique(trimws(strsplit(terms$Genes[i], ",")[[1]])), stringsAsFactors = FALSE)))
long <- long[long$Gene != "", ]
cat(length(unique(long$Gene)), "unique genes in", nrow(terms), "terms\n")

#################################### Gene annotation: direction and cell association ########################################################################

tabRel <- read.csv(paste0(pfad_o, pfad_r, "Q2_relevant_sites_annotated.csv"), stringsAsFactors = FALSE)
siteGene <- do.call(rbind, lapply(seq_len(nrow(tabRel)), function(i) {
  g <- unique(unlist(strsplit(tabRel$Gene[i], ";")))
  g <- g[!is.na(g) & g != ""]
  if (!length(g)) return(NULL)
  data.frame(Gene = g, Site = tabRel$Site[i], Direction = tabRel$Direction[i],
             CellAssociated = tabRel$CellAssociated[i], stringsAsFactors = FALSE)
}))

geneAnn <- do.call(rbind, lapply(split(siteGene, siteGene$Gene), function(d) data.frame(
  Gene = d$Gene[1], nSites = nrow(d),
  Direction = if (all(d$Direction == "decrease")) "Decrease" else if (all(d$Direction == "increase")) "Increase" else "Mixed",
  CellCat = if (all(d$CellAssociated)) "All sites" else if (!any(d$CellAssociated)) "No site" else "Some sites",
  stringsAsFactors = FALSE)))
geneAnn <- geneAnn[geneAnn$Gene %in% long$Gene, ]

unmapped <- setdiff(unique(long$Gene), geneAnn$Gene)
cat(length(unmapped), "genes not matched to the site annotation (symbol differences):",
    paste(unmapped, collapse = ", "), "\n")
if (length(unmapped))
  geneAnn <- rbind(geneAnn, data.frame(Gene = unmapped, nSites = NA, Direction = "Not matched",
                                       CellCat = "Not matched", stringsAsFactors = FALSE))
print(table(Direction = geneAnn$Direction, CellAssociation = geneAnn$CellCat))

#################################### Ordering by shared genes ########################################################################

M <- table(factor(long$ID, levels = terms$ID), long$Gene) > 0
clustOrder <- function(X) if (nrow(X) > 2) hclust(dist(X, method = "binary"), method = "average")$order else seq_len(nrow(X))

geneOrder <- colnames(M)[clustOrder(t(M) * 1)]
termOrder <- unlist(lapply(split(terms$ID, terms$Collection), function(ids) ids[clustOrder(M[ids, , drop = FALSE] * 1)]))

terms$Label <- paste0(terms$Term, "  (", terms$DE, "/", terms$N, ", FDR ", formatC(terms$FDR, format = "e", digits = 1), ")")
labOrder <- terms$Label[match(termOrder, terms$ID)]

#################################### Plot ########################################################################

annRowLabel <- "Sites associated with cell composition"
plotDF <- rbind(
  data.frame(Panel = "Genes", Row = terms$Label[match(long$ID, terms$ID)],
             Collection = terms$Collection[match(long$ID, terms$ID)], Gene = long$Gene,
             Fill = geneAnn$Direction[match(long$Gene, geneAnn$Gene)], stringsAsFactors = FALSE),
  data.frame(Panel = "Cells", Row = annRowLabel, Collection = " ", Gene = geneAnn$Gene,
             Fill = paste0(geneAnn$CellCat, ifelse(geneAnn$CellCat == "Not matched", " ", "")), stringsAsFactors = FALSE))
plotDF$Row <- factor(plotDF$Row, levels = rev(c(annRowLabel, labOrder)))
plotDF$Collection <- factor(plotDF$Collection, levels = c(" ", sort(unique(terms$Collection))))
plotDF$Gene <- factor(plotDF$Gene, levels = geneOrder)

fillCols <- c("Decrease" = "#0072B2", "Increase" = "#D55E00", "Mixed" = "#CC79A7", "Not matched" = "grey70",
              "All sites" = "#006D2C", "Some sites" = "#74C476", "No site" = "grey88", "Not matched " = "grey70")
fillCols <- fillCols[names(fillCols) %in% plotDF$Fill]

pHeat <- ggplot(plotDF, aes(x = Gene, y = Row, fill = Fill)) +
  geom_tile(color = "white", linewidth = 0.3) +
  facet_grid(Collection ~ ., scales = "free_y", space = "free_y") +
  scale_fill_manual(values = fillCols, breaks = names(fillCols), name = NULL) +
  theme_light() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6, face = "italic"),
        axis.text.y = element_text(size = 8), strip.text.y = element_text(angle = 0, color = "black"),
        strip.background = element_rect(fill = "grey92"), panel.grid = element_blank(),
        legend.position = "top", legend.justification = "left") +
  guides(fill = guide_legend(nrow = 1)) +
  labs(x = NULL, y = NULL,
       title = "Genes contributing to the enrichment of perioperative methylation changes",
       subtitle = paste0(nrow(terms), " FDR-significant terms, ", length(geneOrder),
                         " genes; tiles: direction of the methylation change of the gene's relevant sites"))
print(pHeat)

ggsave("pQ2_enrichment_gene_term_heatmap.svg", pHeat,
       width = max(12, 5 + 0.12 * length(geneOrder)), height = 3 + 0.22 * (nrow(terms) + 1), limitsize = FALSE)

#################################### Output ########################################################################

memb <- data.frame(Gene = geneOrder, geneAnn[match(geneOrder, geneAnn$Gene), c("nSites", "Direction", "CellCat")],
                   nTerms = colSums(M)[geneOrder], t(M[termOrder, geneOrder] * 1), check.names = FALSE, row.names = NULL)
names(memb)[-(1:5)] <- terms$Term[match(termOrder, terms$ID)]
write.csv(memb, "Q2_enrichment_gene_term_membership.csv", row.names = FALSE)

cat("\nGenes in most terms:\n")
print(head(memb[order(-memb$nTerms), c("Gene", "nTerms", "nSites", "Direction", "CellCat")], 15), row.names = FALSE)
