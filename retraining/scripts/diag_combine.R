library(LncFinder)
d <- "/mnt/scratch/lemasjoh/BASF/lncRNA_met_dev/retraining/outputs/train_SS/"
a <- readRDS(paste0(d, "folded_v2_mrna_train.rds"))
b <- readRDS(paste0(d, "folded_v2_mrna_test.rds"))
cx <- c(a, b)

info <- function(x, nm) {
  cat(nm, "| class:", class(x), "| length:", length(x),
      "| dim:", if (is.null(dim(x))) "NULL" else dim(x), "\n")
}
info(a, "train"); info(b, "test"); info(cx, "c(train,test)")

cat("\nFirst element of train:\n");  str(a[1], max.level = 2)
cat("\nFirst element of combined:\n"); str(cx[1], max.level = 2)

# elements that are not 3-row matrices (what the MFE step indexes with [3, ])
bad <- function(x) sum(!vapply(x, function(e) !is.null(dim(e)) && nrow(e) == 3, logical(1)))
cat("\nnon-3-row elements: train", bad(a), "| test", bad(b), "| combined", bad(cx), "\n")
