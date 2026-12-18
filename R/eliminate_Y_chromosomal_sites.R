library(minfi)
library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
annEPIC <- as.data.frame(getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19))
write.csv(data.frame(Site = annEPIC$Name[annEPIC$chr == "chrY"]),
          paste0(pfad_o, pfad_r, "EPIC_chrY_sites.csv"), row.names = FALSE)
