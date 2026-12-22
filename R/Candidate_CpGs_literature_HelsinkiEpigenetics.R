#################################### Literature candidate CpGs and genes: descriptive check ####################################
# Purpose (Discussion only, no new analysis of the main study): do CpGs or genes reported in previous pain-related
# DNA methylation studies differ between NP and non-NP patients in the present data?
# Sources:
#   Kwiatkowska 2025 (Diabetes 74:640; painful vs painless diabetic neuropathy, blood, EPIC): 28 CpGs, Tables 3-4, S1-S2
#   Zhou 2025 (Diabetologia 68:1423; incident NP in type 1 diabetes, blood, EPIC): 2 CpGs (high-HbA1c subgroup)
#   Kober 2020 (Mol Pain; paclitaxel-induced neuropathy in breast cancer survivors): 12 CpGs, HIF-1 pathway, Table 1
#   PMID 28764974 (breast pain after breast cancer surgery, pyrosequencing): IL6, TNF, CXCL8 promoter probes
#   PMID 31670854 (neonatal pain exposure, preterm children): SLC6A4 promoter probes
# Tests: Wilcoxon NP vs non-NP in the first (pre-surgery) and second sample, and for the change (second - first);
#   BH correction within the candidate set; direction agreement with the original report where available.
# Only aggregated results are written.

#################################### Libraries and settings ########################################################################

library(minfi)
library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)

dNew <- Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples
colSubject <- "SUBJECT_ID"; colTime <- "FirstSecond"; labFirst <- "first"; labSecond <- "second"
colGroup <- "NP"; labNP <- "NP"; labNonNP <- "non_NP"
stopifnot(all(c(colSubject, colTime, colGroup) %in% names(dNew)))
dNew[[colSubject]] <- as.character(dNew[[colSubject]])

#################################### Candidate list ########################################################################
# ReportedInPain: +1 = higher methylation in the painful / neuropathy group, -1 = lower, NA = not reported or not directional

probeCand <- data.frame(rbind(
  # Kwiatkowska 2025, criterion A (BH-adjusted P < 0.05); direction from Delta beta (painless - painful), sign inverted
  c("Kwiatkowska 2025", "A", "cg00973677", "CHRM2",  -1),
  c("Kwiatkowska 2025", "A", "cg08167727", "SLC5A1", +1),
  c("Kwiatkowska 2025", "A", "cg23672395", "PSMF1",  -1),
  c("Kwiatkowska 2025", "A", "cg03533123", "GCH1",   -1),
  # criterion B (nominal P < 0.01, |Delta beta| > 5%, concordant direction in both cohorts)
  c("Kwiatkowska 2025", "B", "cg27261665", "HYDIN",  +1),
  c("Kwiatkowska 2025", "B", "cg10075506", "MYT1L",  -1),
  c("Kwiatkowska 2025", "B", "cg06201514", "MYT1L",  -1),
  c("Kwiatkowska 2025", "B", "cg21862353", "MYT1L",  -1),
  c("Kwiatkowska 2025", "B", "cg02794906", "DMTN",   +1),   # probe on SNP rs75936484
  c("Kwiatkowska 2025", "B", "cg09670971", "MED16",  -1),
  c("Kwiatkowska 2025", "B", "cg15765251", "MED16",  -1),
  c("Kwiatkowska 2025", "B", "cg25950625", "PLCXD3", -1),
  # criterion C (combined cohorts; new sites only)
  c("Kwiatkowska 2025", "C", "cg10121367", "TMPO",   +1),
  c("Kwiatkowska 2025", "C", "cg23671448", "IREB2",  +1),
  c("Kwiatkowska 2025", "C", "cg11816703", "PHLPP1", +1),
  c("Kwiatkowska 2025", "C", "cg16759545", "F13A1",  +1),
  # criterion D (lowest-P site in significant DMRs; new sites only; no direction reported)
  c("Kwiatkowska 2025", "D", "cg00722325", "AUTS2",     NA),
  c("Kwiatkowska 2025", "D", "cg23928123", "IFIT2",     NA),
  c("Kwiatkowska 2025", "D", "cg16976191", "AFF1",      NA),
  c("Kwiatkowska 2025", "D", "cg01782826", "RCSD1",     NA),
  c("Kwiatkowska 2025", "D", "cg26376157", "XRCC5",     NA),
  c("Kwiatkowska 2025", "D", "cg16004800", "NDUFA9",    NA),
  c("Kwiatkowska 2025", "D", "cg06807993", "AATK",      NA),
  c("Kwiatkowska 2025", "D", "cg14277392", "ZNF471",    NA),
  c("Kwiatkowska 2025", "D", "cg20015168", "C14orf101", NA),
  c("Kwiatkowska 2025", "D", "cg27505538", "STARD5",    NA),
  c("Kwiatkowska 2025", "D", "cg11469061", "PAX6",      NA),
  c("Kwiatkowska 2025", "D", "cg01744133", "TBC1D2",    NA),
  # Zhou 2025: subgroup with baseline HbA1c >= 74 mmol/mol; direction not extracted
  c("Zhou 2025", "subgroup", "cg04986643", "FZR1",   NA),
  c("Zhou 2025", "subgroup", "cg10216151", "ZNF366", NA),
  # Kober 2020, Table 1; ASSUMPTION: positive logFC = higher in patients with neuropathy (check Methods)
  c("Kober 2020", "Table 1", "cg27335386", "TFRC",   -1),
  c("Kober 2020", "Table 1", "cg26126750", "TFRC",   +1),
  c("Kober 2020", "Table 1", "cg14641705", "TFRC",   -1),
  c("Kober 2020", "Table 1", "cg25254330", "TFRC",   +1),
  c("Kober 2020", "Table 1", "cg10781403", "RBX1",   -1),
  c("Kober 2020", "Table 1", "cg19850545", "RBX1",   -1),
  c("Kober 2020", "Table 1", "cg04665109", "PFKL",   +1),
  c("Kober 2020", "Table 1", "cg27370344", "CUL2",   -1),
  c("Kober 2020", "Table 1", "cg03409548", "MKNK1",  +1),
  c("Kober 2020", "Table 1", "cg21365899", "EGLN1",  +1),
  c("Kober 2020", "Table 1", "cg03177631", "LDHA",   -1),
  c("Kober 2020", "Table 1", "cg03016975", "MAP2K2", +1)
), stringsAsFactors = FALSE)
names(probeCand) <- c("Source", "Selection", "Probe", "Gene", "ReportedInPain")
probeCand$ReportedInPain <- as.numeric(probeCand$ReportedInPain)
stopifnot(!any(duplicated(probeCand$Probe)))

# Gene-level candidates: all promoter probes (TSS1500, TSS200, 5'UTR, 1stExon). hg19 annotation uses IL8 for CXCL8.
geneCand <- data.frame(
  Source  = c("PMID 28764974", "PMID 28764974", "PMID 28764974", "PMID 31670854"),
  Gene    = c("IL6", "TNF", "CXCL8", "SLC6A4"),
  AnnName = c("IL6", "TNF", "IL8", "SLC6A4"),
  ReportedInPain = c(NA, +1, NA, NA),   # TNF: higher proximal promoter methylation in mild breast pain; IL6, CXCL8: no difference
  stringsAsFactors = FALSE)

ann <- as.data.frame(getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19))
annGenes  <- strsplit(ann$UCSC_RefGene_Name, ";")
annGroups <- strsplit(ann$UCSC_RefGene_Group, ";")
geneProbes <- do.call(rbind, lapply(seq_len(nrow(geneCand)), function(i) {
  isProm <- mapply(function(g, r) any(g == geneCand$AnnName[i] & r %in% c("TSS1500", "TSS200", "5'UTR", "1stExon")),
                   annGenes, annGroups)
  if (!any(isProm)) return(NULL)
  data.frame(Source = geneCand$Source[i], Selection = "promoter", Probe = ann$Name[isProm],
             Gene = geneCand$Gene[i], ReportedInPain = geneCand$ReportedInPain[i])
}))
cand <- rbind(probeCand, geneProbes[!geneProbes$Probe %in% probeCand$Probe, ])

# Annotation of candidate probes; SNP flags where the annotation provides them
cand <- merge(cand, ann[, intersect(c("Name", "chr", "pos", "UCSC_RefGene_Group", "Relation_to_Island",
                                      "Probe_rs", "CpG_rs", "SBE_rs"), names(ann))],
              by.x = "Probe", by.y = "Name", all.x = TRUE, sort = FALSE)
snpCols <- intersect(c("Probe_rs", "CpG_rs", "SBE_rs"), names(cand))
cand$SNP_in_probe <- if (length(snpCols)) apply(!is.na(cand[, snpCols, drop = FALSE]) & cand[, snpCols, drop = FALSE] != "", 1, any) else NA
cand$InData <- cand$Probe %in% names(dNew)
cat(nrow(cand), "candidate probes;", sum(cand$InData), "present in the data\n")
print(table(cand$Source, cand$InData, dnn = c("Source", "In data")))

#################################### Tests ########################################################################

first  <- dNew[dNew[[colTime]] == labFirst, ]
second <- dNew[dNew[[colTime]] == labSecond, ]
second <- second[match(first[[colSubject]], second[[colSubject]]), ]
stopifnot(identical(first[[colSubject]], second[[colSubject]]))
grp <- first[[colGroup]]

# Effect = median(NP) - median(non-NP); positive = higher methylation in NP
testNP <- function(x, g) {
  ok <- !is.na(x)
  xNP <- x[ok & g == labNP]; xNon <- x[ok & g == labNonNP]
  if (length(xNP) < 3 || length(xNon) < 3) return(c(delta = NA, p = NA))
  c(delta = median(xNP) - median(xNon), p = wilcox.test(xNP, xNon, exact = FALSE)$p.value)
}
range595 <- function(x) unname(diff(quantile(x, c(0.05, 0.95), na.rm = TRUE)))

res <- do.call(rbind, lapply(cand$Probe[cand$InData], function(s) {
  r1 <- testNP(first[[s]], grp); r2 <- testNP(second[[s]], grp); rc <- testNP(second[[s]] - first[[s]], grp)
  data.frame(Probe = s, Range5_95 = round(range595(c(first[[s]], second[[s]])), 3),
             First_delta = r1[["delta"]], First_p = r1[["p"]], Second_delta = r2[["delta"]], Second_p = r2[["p"]],
             Change_delta = rc[["delta"]], Change_p = rc[["p"]])
}))
for (k in c("First", "Second", "Change")) res[[paste0(k, "_FDR")]] <- p.adjust(res[[paste0(k, "_p")]], "BH")
res$Variable <- res$Range5_95 >= 0.05
res <- merge(cand[cand$InData, ], res, by = "Probe", sort = FALSE)
res <- res[order(res$Source, res$Gene, res$Probe), ]

# Direction agreement for probes with a reported direction (first and second sample)
res$Agree_First  <- ifelse(is.na(res$ReportedInPain), NA, sign(res$First_delta)  == res$ReportedInPain)
res$Agree_Second <- ifelse(is.na(res$ReportedInPain), NA, sign(res$Second_delta) == res$ReportedInPain)

#################################### Summary ########################################################################

summ <- do.call(rbind, lapply(split(res, res$Source), function(d) {
  dirOK <- !is.na(d$ReportedInPain)
  binP <- function(a) { a <- a[!is.na(a)]; if (length(a)) binom.test(sum(a), length(a), 0.5)$p.value else NA }
  data.frame(Source = d$Source[1], Probes = nrow(d), NonVariable = sum(!d$Variable),
             First_p05 = sum(d$First_p < 0.05, na.rm = TRUE), Second_p05 = sum(d$Second_p < 0.05, na.rm = TRUE),
             Change_p05 = sum(d$Change_p < 0.05, na.rm = TRUE),
             FDR05_any = sum(d$First_FDR < 0.05 | d$Second_FDR < 0.05 | d$Change_FDR < 0.05, na.rm = TRUE),
             Max_abs_delta = round(max(abs(c(d$First_delta, d$Second_delta)), na.rm = TRUE), 3),
             Directional = sum(dirOK),
             Agree_First = sum(d$Agree_First, na.rm = TRUE), Agree_Second = sum(d$Agree_Second, na.rm = TRUE),
             SignTest_p_First = binP(d$Agree_First), SignTest_p_Second = binP(d$Agree_Second))
}))
print(summ, digits = 3)
cat("Expected nominal p < 0.05 by chance per sample:", round(0.05 * nrow(res), 1), "of", nrow(res), "probes\n")
print(res[res$First_p < 0.05 | res$Second_p < 0.05 | res$Change_p < 0.05,
          c("Source", "Gene", "Probe", "ReportedInPain", "First_delta", "First_p", "Second_delta", "Second_p",
            "Change_delta", "Change_p", "Variable", "SNP_in_probe")], digits = 3)

write.csv(res,  "Candidate_CpGs_literature_results.csv", row.names = FALSE)
write.csv(summ, "Candidate_CpGs_literature_summary.csv", row.names = FALSE)
