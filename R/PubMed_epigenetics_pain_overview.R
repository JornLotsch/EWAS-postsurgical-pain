#################################### PubMed overview: epigenetics and chronic pain ####################################
# Descriptive, title-based classification of PubMed records exported as CSV (PubMed "Save" > CSV).
# Not a systematic review: records are categorized by regular expressions applied to titles only.
# In addition to pain types and epigenetic mechanisms, records are flagged for the clinical context of the
# present study: breast cancer, surgery, nerve injury, and chemotherapy (a competing cause of neuropathic pain
# after breast cancer treatment).
#
# PubMed query (insert the exact query string and the date of the search for reproducibility):
#   QUERY: see Textbox 1 of the manuscript
#   SEARCH DATE: 2026-XX-XX
#   fileAll: all records of the query; fileHuman: same query with the PubMed "Humans" filter.

#################################### Libraries ########################################################################

library(ggplot2)
library(cowplot)
library(reshape2)

pfad_doc <- "/home/joern/Aktuell/HelsinkiEpigeneticcs/07Documentation/"

fileAll   <- paste0(pfad_doc, "csv-chronicpai-set-human.csv")   # 370 records, no filter
fileHuman <- paste0(pfad_doc, "csv-chronicpai-set.csv")         # 258 records, Humans filter

#################################### Read records ########################################################################

readPubMed <- function(f) {
  d <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE, encoding = "UTF-8")
  d <- d[!is.na(d$PMID) & !duplicated(d$PMID), ]
  d$Title <- trimws(d$Title)
  d
}
recAll   <- readPubMed(fileAll)
recHuman <- readPubMed(fileHuman)

# The human subset must be contained in the total set; otherwise the files are swapped or come from different queries
nMissing <- sum(!recHuman$PMID %in% recAll$PMID)
if (nMissing > 0)
  stop(nMissing, " of ", nrow(recHuman), " human records are not in the total set (", nrow(recAll),
       " records). Check whether fileAll and fileHuman are swapped or were exported from different queries.")

recAll$Set <- ifelse(recAll$PMID %in% recHuman$PMID, "Human", "Non-human or not indexed")
cat(nrow(recAll), "records in total;", sum(recAll$Set == "Human"), "in the human subset\n")
# Note: records not yet indexed with MeSH terms (recent publications) may be missed by the "Humans" filter.

#################################### Title-based categories ########################################################################
# Multi-label: a record can belong to several categories. Patterns are case-insensitive.

hasPattern <- function(x, p) grepl(p, x, ignore.case = TRUE, perl = TRUE)

painPatterns <- c(
  "Neuropathic"               = "neuropath|neuralgi|nerve injur|nerve ligation|nerve constriction|sciatica|radiculopath|spared nerve|\\bCIPN\\b|chemotherapy-induced periph",
  "Postoperative / surgical"  = "postoperative|post-operative|postsurgical|post-surgical|after surgery|surgical|incision|mastectomy|thoracotomy|arthroplasty",
  "Back / spine"              = "back pain|lumbar|intervertebral|disc degeneration|nucleus pulposus|neck pain|spinal stenosis",
  "Joint / musculoskeletal"   = "osteoarthrit|arthritis|rheumat|joint|musculoskeletal|tendin|myalgi|muscle pain",
  "Fibromyalgia / widespread" = "fibromyalg|widespread pain",
  "Headache / migraine"       = "migraine|headache",
  "Visceral / pelvic"         = "visceral|irritable bowel|\\bIBS\\b|pelvic|endometriosis|vulvodyni|bladder|cystitis|abdominal pain|dysmenorrh",
  "Cancer pain"               = "cancer pain|cancer-induced|cancer-related pain|bone cancer|tumou?r-induced",
  "Inflammatory pain"         = "inflammatory pain|complete freund|\\bCFA\\b|carrageenan|formalin",
  "Orofacial"                 = "orofacial|temporomandibular|trigeminal|dental|tooth|toothache",
  "Complex regional pain"     = "complex regional|\\bCRPS\\b"
)

# RNA modifications (epitranscriptomics) are kept separate from DNA methylation
rnaModPattern <- "\\bm6A\\b|N6-methyladenosine|\\bm5C\\b|\\bm1A\\b|RNA methyl|METTL3|METTL14|\\bFTO\\b|YTHDF|ALKBH5|NSUN"
dnaMethStrict <- "DNA methyl|DNA hypermethyl|DNA hypomethyl|DNMT|\\bTET[1-3]?\\b|hydroxymethyl|CpG|methylom|epigenome-wide|\\bEWAS\\b"

mechPatterns <- c(
  "DNA methylation"          = NA,   # defined below
  "Histone modification"     = "histone|\\bHDAC|deacetylase|acetylation|\\bH3K|\\bH4K|EZH2|\\bBRD4\\b|bromodomain|chromatin",
  "Non-coding RNA"           = "microRNA|\\bmiRNA|\\bmiR-|lncRNA|long non-?coding|circRNA|circular RNA|non-?coding RNA|\\bncRNA|piRNA",
  "RNA modification"         = rnaModPattern,
  "Epigenetic aging"         = "epigenetic clock|epigenetic age|DNAm ?age|GrimAge|PhenoAge|biological ag"
)

# Clinical context of the present study (neuropathic pain after nerve injury during breast cancer surgery)
contextPatterns <- c(
  "Breast cancer"           = "breast|mammary|mastectom",
  "Surgery"                 = "surg|postoperative|post-operative|operation|mastectom|thoracotomy|arthroplasty|incision",
  "Nerve injury"            = "nerve injur|nerve damage|nerve lesion|nerve ligation|nerve constriction|nerve transection|spared nerve|axotomy|\\bSNI\\b|\\bCCI\\b|\\bSNL\\b",
  "Chemotherapy"            = "chemotherap|paclitaxel|docetaxel|taxane|oxaliplatin|vincristine|bortezomib|\\bCIPN\\b"
)

speciesPattern <- c("Rodent" = "\\brats?\\b|\\bmice\\b|\\bmouse\\b|murine|rodent")
sourcePattern  <- c("Blood / peripheral" = "blood|peripheral blood|leukocyte|lymphocyte|monocyte|plasma|serum|saliva|buccal")
designPattern  <- c("Prediction / prognosis" = "predict|prognos|risk factor|biomarker|longitudinal|prospective")

classify <- function(d) {
  t <- d$Title
  for (k in names(painPatterns)) d[[paste0("Pain_", k)]] <- hasPattern(t, painPatterns[[k]])
  isRNA <- hasPattern(t, rnaModPattern)
  d[["Mech_DNA methylation"]] <- hasPattern(t, dnaMethStrict) |
    (hasPattern(t, "methylation") & !isRNA)
  for (k in setdiff(names(mechPatterns), "DNA methylation")) d[[paste0("Mech_", k)]] <- hasPattern(t, mechPatterns[[k]])
  d[["Mech_Epigenetics, unspecified"]] <- hasPattern(t, "epigen") &
    !rowSums(d[, grep("^Mech_", names(d)), drop = FALSE])
  for (k in names(contextPatterns)) d[[paste0("Context_", k)]] <- hasPattern(t, contextPatterns[[k]])
  d$Rodent           <- hasPattern(t, speciesPattern[[1]])
  d$BloodPeripheral  <- hasPattern(t, sourcePattern[[1]])
  d$PredictionDesign <- hasPattern(t, designPattern[[1]])
  d$PainUnclassified <- !rowSums(d[, grep("^Pain_", names(d)), drop = FALSE])
  d$MechUnclassified <- !rowSums(d[, grep("^Mech_", names(d)), drop = FALSE])
  d
}
recAll <- classify(recAll)

#################################### Counts ########################################################################

countBy <- function(d, prefix) {
  cols <- grep(paste0("^", prefix), names(d), value = TRUE)
  do.call(rbind, lapply(split(d, d$Set), function(s)
    data.frame(Set = s$Set[1], Category = sub(prefix, "", cols), n = colSums(s[, cols, drop = FALSE]),
               pct = round(100 * colSums(s[, cols, drop = FALSE]) / nrow(s), 1))))
}
painCounts <- countBy(recAll, "Pain_")
mechCounts <- countBy(recAll, "Mech_")
contextCounts <- countBy(recAll, "Context_")
print(painCounts); print(mechCounts); print(contextCounts)
cat("Unclassified by pain type:", sum(recAll$PainUnclassified), "; by mechanism:", sum(recAll$MechUnclassified), "\n")

# Records closest to the present study: human, DNA methylation, blood, prediction / prognosis
closest <- recAll[recAll$Set == "Human" & recAll[["Mech_DNA methylation"]] & recAll$BloodPeripheral, ]
cat(nrow(closest), "human records on DNA methylation in blood;",
    sum(closest$PredictionDesign), "of these with prediction / prognosis terms in the title\n")

# Records matching the clinical context of the present study, listed for manual reading
isNP      <- recAll$Pain_Neuropathic | recAll$`Context_Nerve injury`
isSurgery <- recAll$Context_Surgery | recAll$`Pain_Postoperative / surgical`
isBreast  <- recAll$`Context_Breast cancer`
contextHits <- data.frame(
  Criterion = c("Breast cancer", "Breast cancer and surgery", "Breast cancer and neuropathic pain or nerve injury",
                "Surgery and neuropathic pain or nerve injury", "Breast cancer, surgery and neuropathic pain or nerve injury",
                "Surgery and DNA methylation", "Surgery, neuropathic pain or nerve injury, DNA methylation, human"),
  n = c(sum(isBreast), sum(isBreast & isSurgery), sum(isBreast & isNP), sum(isSurgery & isNP),
        sum(isBreast & isSurgery & isNP), sum(isSurgery & recAll$`Mech_DNA methylation`),
        sum(isSurgery & isNP & recAll$`Mech_DNA methylation` & recAll$Set == "Human")))
print(contextHits)

contextList <- recAll[isBreast | (isSurgery & isNP),
                      c("PMID", "Title", "First Author", "Journal/Book", "Publication Year", "Set",
                        "Context_Breast cancer", "Context_Surgery", "Context_Nerve injury", "Context_Chemotherapy",
                        "Pain_Neuropathic", "Mech_DNA methylation", "BloodPeripheral", "Rodent")]
contextList <- contextList[order(-contextList$`Publication Year`), ]
write.csv(contextList, "PubMed_records_breast_cancer_surgery_NP.csv", row.names = FALSE)
cat(nrow(contextList), "records on breast cancer or on surgery with neuropathic pain / nerve injury written for manual reading\n")

yearCounts <- as.data.frame(table(Year = recAll$`Publication Year`, Set = recAll$Set))
yearCounts$Year <- as.integer(as.character(yearCounts$Year))

#################################### Figure ########################################################################

setCols <- c("Human" = "#E69F00", "Non-human or not indexed" = "#56B4E9")

pA <- ggplot(yearCounts, aes(x = Year, y = Freq, fill = Set)) +
  geom_col() +
  scale_fill_manual(values = setCols) +
  theme_light() + theme(legend.position = "inside", legend.position.inside = c(0.25, 0.8)) +
  labs(title = "Records per publication year", x = "Publication year", y = "Number of records", fill = NULL)

plotCat <- function(cnt, title) {
  ord <- names(sort(tapply(cnt$n, cnt$Category, sum)))
  cnt$Category <- factor(cnt$Category, levels = ord)
  ggplot(cnt, aes(x = n, y = Category, fill = Set)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.75) +
    scale_fill_manual(values = setCols) +
    theme_light() + theme(legend.position = "none") +
    labs(title = title, x = "Number of records (multiple categories possible)", y = NULL)
}
pB <- plotCat(painCounts, "Pain type or setting")
pC <- plotCat(mechCounts, "Epigenetic mechanism")
pD <- plotCat(contextCounts, "Clinical context of the present study")

panels <- plot_grid(pA, pB, pC, pD, ncol = 1, labels = LETTERS[1:4], rel_heights = c(0.8, 1.1, 0.8, 0.6),
                    align = "v", axis = "lr")
figTitle <- ggdraw() + draw_label("PubMed records on epigenetics and chronic pain", fontface = "bold", size = 15, x = 0.01, hjust = 0)
figSub   <- ggdraw() + draw_label(paste0(nrow(recAll), " records (", sum(recAll$Set == "Human"),
                                         " in the human subset); categories assigned from titles by regular expressions"),
                                  size = 11, x = 0.01, hjust = 0)
pPubMed <- plot_grid(figTitle, figSub, panels, ncol = 1, rel_heights = c(0.035, 0.025, 1))
print(pPubMed)
ggsave("pPubMed_epigenetics_pain.svg", pPubMed, width = 10, height = 15)

#################################### Output and plausibility check ########################################################################

write.csv(recAll,     "PubMed_epigenetics_pain_classified.csv", row.names = FALSE)
write.csv(rbind(cbind(Dimension = "Pain", painCounts), cbind(Dimension = "Mechanism", mechCounts),
                cbind(Dimension = "Context", contextCounts)),
          "PubMed_epigenetics_pain_counts.csv", row.names = FALSE)

# Random sample of titles for manual verification of the classification
set.seed(42)
checkSample <- recAll[sample(nrow(recAll), min(100, nrow(recAll))),
                      c("PMID", "Title", grep("^Pain_|^Mech_|^Context_", names(recAll), value = TRUE))]
write.csv(checkSample, "PubMed_classification_check_sample.csv", row.names = FALSE)
