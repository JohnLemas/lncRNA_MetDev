library(LncFinder)
d <- "/mnt/scratch/lemasjoh/BASF/lncRNA_met_dev/retraining/outputs/train_SS/"
model <- readRDS(paste0(d, "Plant_model_SS_split.rds"))
freq  <- readRDS(paste0(d, "frequencies_SS_split.rds"))
m_te  <- readRDS(paste0(d, "heldout_mrna.rds"))
l_te  <- readRDS(paste0(d, "heldout_lncrna.rds"))

pred <- function(ss) lnc_finder(ss, SS.features = TRUE, format = "SS",
                                frequencies.file = freq, svm.model = model,
                                parallel.cores = 8)
rm <- pred(m_te); rl <- pred(l_te)
print(head(rl))                       # confirm the label column name and values
is_lnc <- function(r) grepl("non", r$Pred, ignore.case = TRUE)

TP <- sum(is_lnc(rl)); FN <- sum(!is_lnc(rl))   # lncRNAs called lnc / missed
TN <- sum(!is_lnc(rm)); FP <- sum(is_lnc(rm))   # mRNAs called coding / called lnc
sens <- TP/(TP+FN); spec <- TN/(TN+FP); prec <- TP/(TP+FP)
acc  <- (TP+TN)/(TP+TN+FP+FN)
mcc  <- (TP*TN - FP*FN)/sqrt(as.numeric(TP+FP)*(TP+FN)*(TN+FP)*(TN+FN))
res <- data.frame(n_lnc = TP+FN, n_mrna = TN+FP, sensitivity = sens,
                  specificity = spec, precision = prec, accuracy = acc, MCC = mcc)
print(res)
write.csv(res, paste0(d, "heldout_eval.csv"), row.names = FALSE)
