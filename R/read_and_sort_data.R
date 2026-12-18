source("/home/joern/Aktuell/HelsinkiEpigeneticcs/08AnalyseProgramme/R/main_HelsinkiEpigenetics.R")

#################################### Read data  ########################################################################

# Commented , run only once

# Brepaingen_classification <- read_excel(paste0(pfad_o, pfad_u1, "BrePainGen-metylaatio/Brepaingen_classification.xlsx"))
# # View(Brepaingen_classification)
#
# # Brepaingen
# Brepaingen_non_NP_Samples_Avg_Beta <- read_tsv(paste0(pfad_o, pfad_data, "Brepaingen_non-NP_Samples_Avg_Beta.txt"))
# head(Brepaingen_non_NP_Samples_Avg_Beta)
# rownames(Brepaingen_non_NP_Samples_Avg_Beta) <- Brepaingen_non_NP_Samples_Avg_Beta$TargetID
#
# Brepaingen_NP_Samples_Avg_Beta <- read_tsv(paste0(pfad_o, pfad_data, "Brepaingen_NP_Samples_Avg_Beta.txt"))
# head(Brepaingen_NP_Samples_Avg_Beta)
# rownames(Brepaingen_NP_Samples_Avg_Beta) <- Brepaingen_NP_Samples_Avg_Beta$TargetID
#
# Brepaingen_NP_non_NP_Samples_Avg_Beta <- rbind.data.frame(
#   cbind.data.frame(NP = "non_NP", Brepaingen_non_NP_Samples_Avg_Beta),
#   cbind.data.frame(NP = "NP", Brepaingen_NP_Samples_Avg_Beta)
# )
#
# rownames(Brepaingen_NP_non_NP_Samples_Avg_Beta) <- Brepaingen_NP_non_NP_Samples_Avg_Beta$TargetID
#
#
# # Neuropain
# Neuropain_non_NP_Samples_Avg_Beta <- read_tsv(paste0(pfad_o, pfad_data, "Neuropain_non-NP_Samples_Avg_Beta.txt"))
# head(Neuropain_non_NP_Samples_Avg_Beta)
# rownames(Neuropain_non_NP_Samples_Avg_Beta) <- Neuropain_non_NP_Samples_Avg_Beta$TargetID
#
# Neuropain_NP_Samples_Avg_Beta <- read_tsv(paste0(pfad_o, pfad_data, "Neuropain_NP_Samples_Avg_Beta.txt"))
# head(Neuropain_NP_Samples_Avg_Beta)
# rownames(Neuropain_NP_Samples_Avg_Beta) <- Neuropain_NP_Samples_Avg_Beta$TargetID
#
# Neuropain_NP_non_NP_Samples_Avg_Beta <- rbind.data.frame(
#   cbind.data.frame(NP = "non_NP", Neuropain_non_NP_Samples_Avg_Beta),
#   cbind.data.frame(NP = "NP", Neuropain_NP_Samples_Avg_Beta)
# )
#
# rownames(Neuropain_NP_non_NP_Samples_Avg_Beta) <- Neuropain_NP_non_NP_Samples_Avg_Beta$TargetID

#################################### Merge data  ########################################################################

# Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta <- rbind.data.frame(
#   Brepaingen_NP_non_NP_Samples_Avg_Beta,
#   Neuropain_NP_non_NP_Samples_Avg_Beta
# )
#
# Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_first10cols <- Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta[, 1:10]
# View(Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_first10cols)
#
# TagetID_asClassification <- gsub(".AVG_Beta", "", Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_first10cols$TargetID)
#
# Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta$lab_sample <- TagetID_asClassification
#
# Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged <-
#   merge(Brepaingen_classification, Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta, by = "lab_sample")
# Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_first10cols <- Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged[, 1:10]
# View(Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_first10cols)
#
# #################################### Sort data  ########################################################################
#
# Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_first10cols$FirstSecond <- "first"
# Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_first10cols$FirstSecond[
#   Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_first10cols$PROJECT == "Neuropain"
# ] <- "second"
# Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_first10cols$FirstSecondNumeric <-
#   ifelse(Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_first10cols$FirstSecond == "first", 1, 2)
# View(Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_first10cols)
# Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_first10cols_ordered <-
#   Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_first10cols[order(
#     Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_first10cols$SUBJECT_ID,
#     Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_first10cols$FirstSecondNumeric
#   ), ]
# View(Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_first10cols_ordered)
#
# #################################### Remove subjects with != two samples  ########################################################################
#
# Subjects_No2Sample <- as.numeric(names(which(table(Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_first10cols_ordered$SUBJECT_ID) != 2)))
#
#
# Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged$FirstSecond <- Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_first10cols$FirstSecond
# Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged$FirstSecondNumeric <- Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_first10cols$FirstSecondNumeric
# rownames(Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged) <- Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged$lab_sample
#
# Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered <-
#   Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged[order(
#     Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged$SUBJECT_ID,
#     Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged$FirstSecondNumeric
#   ), ]
#
# Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples <-
#   Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered[Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered$SUBJECT_ID != Subjects_No2Sample, ]
# dim(Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples)
# cg_vars <- names(Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples)[grep("cg|ch|rs\\d+", names(Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples))]
# all_vars <- names(Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples)
# length(cg_vars)
# length(all_vars)
#
# Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples_ch <-
#   Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples[,grep("ch", names(Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples))]
#
# Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples$SUBJECT_ID


# save.image(file = paste0(pfad_o, pfad_r, "HelsinkiEpigenetics_raw.Rdata"))
# load(file = paste0(pfad_o, pfad_r, "HelsinkiEpigenetics_raw.Rdata"))

# write.csv(data.frame(Var = cg_vars), "Varnames.csv")
# write.csv(data.frame(Var = all_vars), "Varnames_all.csv")

#################################### Look at sizes  ########################################################################

# dim(Brepaingen_NP_non_NP_Samples_Avg_Beta)
# table(Brepaingen_NP_non_NP_Samples_Avg_Beta$NP)
#
# dim(Neuropain_NP_non_NP_Samples_Avg_Beta)
# table(Neuropain_NP_non_NP_Samples_Avg_Beta$NP)

#################################### Write main data  matrix ########################################################################

write.csv(Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples, "Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples.csv")

#################################### Select first pro-OP samples  and asplit traiubng/test pre-OP ########################################################################

Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples_First <-
  Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples[
    Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples$FirstSecond == "first",]

dim(Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples)
dim(Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples_First)

table(Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples$class)
table(Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples$NP)

set.seed(42)
inTraining <- createDataPartition(Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples_First$NP, p = .8, list = FALSE)

Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples_First_training <-
  Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples_First[inTraining,]

Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples_First_validation <-
  Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples_First[-inTraining,]

dim(Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples_First_training)
dim(Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples_First_validation)

write.csv(Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples_First_training,
          "Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples_First_training.csv")
write.csv(Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples_First_validation  ,
          "Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples_First_validation.csv")

# Batches check

head(Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples[,1:10])
table(Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples$lab_sample)
table(Brepaingen_Neuropain_NP_non_NP_Samples_Avg_Beta_merged_ordered_all2samples$SAMPLE_ID)


# save.image(file = paste0(pfad_o, pfad_r, "HelsinkiEpigenetics_finished.Rdata"))
# load(file = paste0(pfad_o, pfad_r, "HelsinkiEpigenetics_finished.Rdata"))
