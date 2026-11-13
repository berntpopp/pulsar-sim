#!/usr/bin/env Rscript
# H13: Polyester on the shared abundance table (exact fragment counts per transcript, no NB draw).
#   Rscript simbench_polyester.R <counts.tsv> <txome.fa> <out_dir> <seed>
# Geuvadis-like library: 2x75, unstranded, Illumina empirical error model. Fragments: Polyester's normal
# model draws negative lengths at sd 90 (and then crashes), so a custom log-normal density with mean 185 /
# sd 90 (median 164, sigma 0.47; the H4d Geuvadis fit, also what pulsar-sim is given) is used instead.
args <- commandArgs(trailingOnly = TRUE)
suppressMessages({ library(polyester); library(Biostrings); library(logspline) })
set.seed(as.integer(args[4]))
dens <- logspline(rlnorm(20000, log(164), 0.47), lbound = 0)
cnt <- read.table(args[1], sep = "\t", col.names = c("id", "n"), stringsAsFactors = FALSE)
fa <- readDNAStringSet(args[2])
names(fa) <- sub(" .*", "", names(fa))
fa <- fa[cnt$id]
txfa <- file.path(args[3], "tx.fa")
writeXStringSet(fa, txfa)
simulate_experiment_countmat(txfa, readmat = matrix(cnt$n, ncol = 1), outdir = args[3], paired = TRUE,
  readlen = 75, distr = "custom", custdens = dens, error_model = "illumina5", bias = "none",
  strand_specific = FALSE, seed = as.integer(args[4]))
unlink(txfa)
cat("polyester version", as.character(packageVersion("polyester")), "\n")
