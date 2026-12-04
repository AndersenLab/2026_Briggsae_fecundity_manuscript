

rm(list = ls())

library(ggplot2)
library(tidyr)
library(ggplot2)
library(dplyr)
library(ggrepel)
#install.packages("cowplot")
library(cowplot)
library(RColorBrewer)
#install.packages("readxl")
library(readxl)
library(dplyr)
#install.packages("readr")
library(readr)


d.all1 <- fread("Desktop/2026_Briggsae_fecundity_manuscript/processed_data/nemascan/20260903_1/avg_BS/fine_mapping/inbred/X_14531153_18159901/avg_BS_inbred_X_14531153_18159901.annotated.gwa" )

# Format data
d.all1 <- d.all1 %>%
  mutate(
    CHROM = CHR,
    POS = POS,
    marker = paste0(CHR, ":", POS),
    log10p = -log10(P)
  )

# Remove mitochondria if present
d.all1 <- d.all1 %>%
  filter(CHROM != "MtDNA")

##filter by consequences = missense

fine_mapping_filtered <- d.all1 %>%
  filter(
   log10p > 3,
    CONSEQUENCE %in% c(
      "Missense",
      "Stop gained",
      "Stop lost",
      "Start lost",
      "Nonframeshift deletion",
      "Splice region"
    ),
    LD > 0.3
  )

write.csv(fine_maping_fitered, "Desktop/2026_Briggsae_fecundity_manuscript/tables/supplementary/tableS5.csv", row.names = FALSE)
