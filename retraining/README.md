# LncFinder plant model retrained with secondary-structure features

LncFinder's built-in models are human, mouse and wheat. The published plant
retraining (Plant-LncRNA-pipeline-v2) ships `Plant_model.rda`, but it was built with
`SS.features = FALSE`, so it is sequence-only. This repo retrains that model with
`SS.features = TRUE`, using the authors' curated training data, and packages it for
use in a container.

- Model files: `Plant_model_SS_final.rds` + `frequencies_SS_final.rds` (always used as a pair)
- Requires **LncFinder 1.1.6** (the version used for training) and ViennaRNA's `RNAfold`
- Original data and method:\
Tian, X.-C. et al. Plant-LncPipe: a computational pipeline providing significant improvement in
plant lncRNA identification. Horticulture Research 11, uhae041 (2024)

Repository:
[LncRNA-retraining](https://github.com/xuechantian/LncRNA-retraining)

## Training data

The authors' manually curated sets (`mRNA.fasta` = CDS, `lncRNA.fasta`), found in a repo
separate from their prediction pipeline. After a 200-5000 nt length filter (the same
window the prediction wrapper applies): **10,728 mRNA and 10,852 lncRNA** sequences.
Positives span several monocot and dicot species.

## Method

`scripts/train_lncfinder_ss.R`, run on SLURM (`ss_retraining.sb`) inside the container:

1. Fold every sequence once with `run_RNAfold()` (the slow step) and cache it as
   `folded_v2_{mrna,lncrna}_all.rds`.
2. **Split run:** hold out 20% of each class, build frequencies from the train subset only,
   train, save `*_split` files plus the held-out sets.
3. `make_frequencies(..., SS.features = TRUE, cds.format = "SS", lnc.format = "SS",
   check.cds = TRUE)`, then `build_model()` with the authors' grid
   (gamma 2^(-5..0), cost 1/4/8/16/24/32, 10-fold CV, seed 1).
4. `scripts/eval_heldout.R` scores the held-out set with `lnc_finder()`.
5. **Final run:** `--final` retrains on all the data, reusing the cached folds, and writes
   `Plant_model_SS_final.rds` and `frequencies_SS_final.rds`.

```bash
Rscript train_lncfinder_ss.R --mrna mRNA.fasta --lncrna lncRNA.fasta --outdir outputs/train_SS --cores 32
Rscript eval_heldout.R                      # sanity-check the split model first
Rscript train_lncfinder_ss.R ... --final    # then train the shipped model
```

## Results (split model, held-out 2,170 lncRNA / 2,146 mRNA)

| sensitivity | specificity | precision | accuracy | MCC |
|---|---|---|---|---|
| 0.992 | 0.835 | 0.859 | 0.914 | 0.838 |

Cross-validation on the training split gave similar numbers (accuracy 0.919, kappa 0.837).
The final model has no held-out set, since it is trained on everything.

## Using the model

The container (`lncfinder.def`) holds LncFinder 1.1.6, ViennaRNA and the wrapper
`lncFinder.R`. The model is not in the image; the wrapper reads it from a directory or
downloads it:

```bash
singularity run lncfinder.sif -i candidates.fasta -o out.csv -p 8 \
    -m plant_ss --model_dir /path/to/models --model_url <base URL of the two .rds files>
```

Other options: `-m wheat|human|mouse`, or `-m <model.rds> --freq <frequencies.rds>`.
Output keeps LncFinder's columns, including `Pred` (Coding / NonCoding) and
`Coding.Potential`.

## Caveats

- About 16% of held-out mRNAs were called NonCoding. Real transcriptomes have far more
  mRNAs than lncRNAs, so expect lower precision than the table; use this as one vote in an
  ensemble, or raise the `Coding.Potential` cutoff for stricter calls.
- Held-out sequences come from the training species. Transfer to other species is untested.
- The training labels are curated but not experimentally validated for every lncRNA.

## Things that went wrong (so you don't repeat them)

- `run_RNAfold()` returns a 3-row `data.frame` (sequence / structure / MFE), one column per
  sequence. Never merge folds with `c()`, which flattens it to a list and breaks
  `build_model` (`Sequences[3, ] : incorrect number of dimensions`). Subset columns instead.
- In 1.1.6 the SS branch of `make_frequencies()` reads `mRNA.seq`, not `cds.seq`; pass the
  folded mRNAs as both.
- `check.cds = TRUE` trims each CDS to its longest ORF. It does not require an ATG/stop
  codon, so a stricter hand-written filter dropped 77% of the mRNAs.
- LncFinder counts lowercase k-mers (`seqinr::read.fasta` output); uppercase test sequences
  fail with `object 'freq.res' not found`.
- 1.1.6 has no `eval_model()`; evaluate with `lnc_finder()` and tabulate.
- Installing with `remotes::install_version()` pulled newer dependencies and broke the
  build (`select_vars is not exported by dplyr`); use plain `install.packages()` and check
  the installed version afterwards.
