#!/usr/bin/env Rscript
library(optparse); library(seqinr); library(LncFinder)

opt <- parse_args(OptionParser(option_list = list(
  make_option("--mrna",      type="character", help="training mRNA (CDS) FASTA"),
  make_option("--lncrna",    type="character", help="training lncRNA FASTA"),
  make_option("--outdir",    type="character", help="output directory"),
  make_option("--cores",     type="integer", default=8),
  make_option("--seed",      type="integer", default=1),
  make_option("--test_frac", type="double",  default=0.2,
              help="held-out fraction for the split run [default %default]"),
  make_option("--min_len",   type="integer", default=200),
  make_option("--max_len",   type="integer", default=5000),
  make_option("--final",     action="store_true", default=FALSE,
              help="train on ALL data (no split); reuses the cached folds")
)))
if (is.null(opt$mrna) || is.null(opt$lncrna) || is.null(opt$outdir))
  stop("--mrna, --lncrna and --outdir are required", call. = FALSE)
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)

# ---- load + length filter (same window as the prediction wrapper) ----
load_filter <- function(f) {
  s <- read.fasta(f, seqtype = "DNA", as.string = TRUE)
  l <- sapply(s, nchar)
  s[l >= opt$min_len & l <= opt$max_len]
}
mrna   <- load_filter(opt$mrna)
lncrna <- load_filter(opt$lncrna)
cat(sprintf("Training set: %d mRNA, %d lncRNA\n", length(mrna), length(lncrna)))
if (length(mrna) == 0 || length(lncrna) == 0)
  stop("An empty class after filtering; check the input FASTAs", call. = FALSE)

# ---- RNAfold once per class, cached; sanity-check the structure ----
check_folds <- function(x, name, n_expected) {
  if (!is.data.frame(x) || nrow(x) != 3)
    stop(sprintf(paste0("%s: expected a 3-row data.frame from run_RNAfold ",
                        "(sequence / structure / MFE), got class '%s'%s; ",
                        "delete the cache and rerun"),
                 name, class(x)[1],
                 if (is.null(dim(x))) "" else sprintf(" with %d rows", nrow(x))),
         call. = FALSE)
  if (ncol(x) != n_expected)
    stop(sprintf("%s: %d folded sequences but %d expected; delete the cache and rerun",
                 name, ncol(x), n_expected), call. = FALSE)
  cat(sprintf("%s: %d folded sequences (3-row data.frame)\n", name, ncol(x)))
  invisible(x)
}
fold <- function(seqs, tag) {
  rds <- file.path(opt$outdir, paste0("folded_v2_", tag, ".rds"))
  if (file.exists(rds)) {
    cat("Using cached folds:", rds, "\n"); ss <- readRDS(rds)
  } else {
    ss <- run_RNAfold(seqs, RNAfold.path = "RNAfold", parallel.cores = opt$cores)
    saveRDS(ss, rds)
  }
  check_folds(ss, tag, length(seqs))
}
m_all <- fold(mrna,   "mrna_all")
l_all <- fold(lncrna, "lncrna_all")

# separate seeds per class so one class's size can't change the other's split
split_idx <- function(n, seed) {
  set.seed(seed); te <- sample(n, round(n * opt$test_frac))
  list(te = te, tr = setdiff(seq_len(n), te))
}

if (!opt$final) {
  # ---------- split run: train on the train subset, hold out the rest ----------
  mi <- split_idx(length(m_all), opt$seed)
  li <- split_idx(length(l_all), opt$seed + 1)
  m_tr <- m_all[mi$tr]; m_te <- m_all[mi$te]
  l_tr <- l_all[li$tr]; l_te <- l_all[li$te]
  saveRDS(m_te, file.path(opt$outdir, "heldout_mrna.rds"))
  saveRDS(l_te, file.path(opt$outdir, "heldout_lncrna.rds"))
  cat(sprintf("Split: train %d mRNA / %d lncRNA; held out %d / %d\n",
              length(m_tr), length(l_tr), length(m_te), length(l_te)))
  tag <- "split"
} else {
  m_tr <- m_all; l_tr <- l_all
  tag <- "final"
}

# ---- frequencies (mRNA passed as both cds.seq and mRNA.seq: a quirk of
#      LncFinder 1.1.6's SS branch; check.cds = TRUE matches the authors) ----
freq <- make_frequencies(
  cds.seq = m_tr, mRNA.seq = m_tr, lncRNA.seq = l_tr,
  SS.features = TRUE, cds.format = "SS", lnc.format = "SS",
  check.cds = TRUE, ignore.illegal = TRUE)
saveRDS(freq, file.path(opt$outdir, sprintf("frequencies_SS_%s.rds", tag)))

# ---- train (authors' hyperparameter grid) ----
model <- build_model(
  lncRNA.seq = l_tr, mRNA.seq = m_tr, frequencies.file = freq,
  SS.features = TRUE, lncRNA.format = "SS", mRNA.format = "SS",
  parallel.cores = opt$cores, folds.num = 10, seed = opt$seed,
  gamma.range = (2^seq(-5, 0, 1)), cost.range = c(1, 4, 8, 16, 24, 32))
saveRDS(model, file.path(opt$outdir, sprintf("Plant_model_SS_%s.rds", tag)))

# held-out evaluation lives in scripts/eval_heldout.R (LncFinder 1.1.6 has no eval_model)
cat("Done:", tag, "run\n")