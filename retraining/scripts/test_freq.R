library(LncFinder)
d <- "/mnt/scratch/lemasjoh/BASF/lncRNA_met_dev/retraining/outputs/train_SS/"
m <- readRDS(paste0(d, "folded_v2_mrna_train.rds"))[1:50]
l <- readRDS(paste0(d, "folded_v2_lncrna_train.rds"))[1:50]
f <- make_frequencies(cds.seq = m, mRNA.seq = m, lncRNA.seq = l,
                      SS.features = TRUE, cds.format = "SS", lnc.format = "SS",
                      check.cds = TRUE, ignore.illegal = TRUE)
str(f, max.level = 1)