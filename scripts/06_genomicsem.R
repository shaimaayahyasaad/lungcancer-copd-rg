# Genomic SEM: lung cancer-COPD genetic correlation remaining after modelling smoking liability.
suppressMessages(library(GenomicSEM))
traits <- c("munged/C3_BRONCHUS_LUNG_WIDE.harm.sumstats.gz", "munged/J10_COPD.harm.sumstats.gz",
            "munged/GSCAN_SmkInit.harm.sumstats.gz", "munged/GSCAN_CigDay.harm.sumstats.gz")
tn <- c("LC", "COPD", "SI", "CPD")
if (file.exists("results/gsem_ldsc.rds")) {
  L <- readRDS("results/gsem_ldsc.rds")
} else {
  L <- ldsc(traits = traits, sample.prev = rep(NA, 4), population.prev = rep(NA, 4),
            ld = "ref/gsem_eur", wld = "ref/gsem_eur", trait.names = tn, chr = 1,
            ldsc.log = "results/gsem_ldsc")
  saveRDS(L, "results/gsem_ldsc.rds")
}
cat("\nGenetic correlation matrix (sanity check vs LDSC):\n")
print(round(cov2cor(L$S), 3))
models <- list(
  smoking_initiation = "LC ~ SI\nCOPD ~ SI\nLC ~~ COPD",
  cigs_per_day       = "LC ~ CPD\nCOPD ~ CPD\nLC ~~ COPD",
  both               = "LC ~ SI + CPD\nCOPD ~ SI + CPD\nLC ~~ COPD")
for (m in names(models)) {
  fit <- usermodel(L, estimation = "DWLS", model = models[[m]])
  cat("\n=== Model:", m, "===\n")
  print(fit$results, row.names = FALSE)
  write.table(fit$results, paste0("results/gsem_", m, ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}
