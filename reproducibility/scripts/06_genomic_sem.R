# =============================================================================
# 06_genomic_sem.R - genetic overlap beyond smoking (Methods 2.6)
# Run with:  bash scripts/06_genomic_sem.sh   (activates the gsem_rerun environment)
# Step 1: Genomic SEM's multivariable LDSC on lung cancer (LC), COPD, smoking
#         initiation (SI) and cigarettes per day (CPD).
# Step 2: saturated models regressing LC and COPD on smoking liability (SI, CPD, or
#         both), with the LC~~COPD residual covariance free.
# Share not via smoking = standardised residual covariance / total LC-COPD rg.
# =============================================================================
suppressMessages({ library(GenomicSEM); library(data.table) })
gdir <- "ref/gsem_eur"; dir.create(gdir, showWarnings = FALSE)
for (ext in c(".l2.ldscore.gz", ".l2.M_5_50")) {             # genome-wide file given as "chromosome 1"
  dst <- file.path(gdir, paste0("1", ext))
  if (!file.exists(dst)) file.symlink(normalizePath(paste0("ref/UKBB.EUR.rsid", ext)), dst)
}
traits <- sprintf("munged/%s.harm.sumstats.gz", c("C3_BRONCHUS_LUNG_WIDE", "J10_COPD", "GSCAN_SmkInit", "GSCAN_CigDay"))
tn <- c("LC", "COPD", "SI", "CPD")
L <- ldsc(traits = traits, sample.prev = rep(NA, 4), population.prev = rep(NA, 4),
          ld = gdir, wld = gdir, trait.names = tn, chr = 1, ldsc.log = "results/gsem_ldsc")
saveRDS(L, "results/gsem_ldsc.rds")
rgm <- cov2cor(L$S); dimnames(rgm) <- list(tn, tn)
cat("\nGenetic correlations (Genomic SEM LDSC step):\n"); print(round(rgm, 4))

models <- list(smoking_initiation = "LC ~ SI\nCOPD ~ SI\nLC ~~ COPD",
               cigs_per_day       = "LC ~ CPD\nCOPD ~ CPD\nLC ~~ COPD",
               both               = "LC ~ SI + CPD\nCOPD ~ SI + CPD\nLC ~~ COPD")
summ <- list()
for (m in names(models)) {
  fit <- usermodel(L, estimation = "DWLS", model = models[[m]])
  res <- as.data.table(fit$results)
  cat("\n=== Model:", m, "===\n"); print(res)
  fwrite(res, sprintf("results/gsem_%s.tsv", m), sep = "\t")
  r <- res[lhs == "LC" & op == "~~" & rhs == "COPD"]
  v <- res[op == "~~" & lhs == rhs & lhs %in% c("LC", "COPD")]
  summ[[m]] <- data.table(model = m, residual_cov_std = as.numeric(r$STD_Genotype),
    se = as.numeric(r$STD_Genotype_SE), p = as.numeric(r$p_value),
    residual_rg = as.numeric(r$STD_Genotype) / sqrt(prod(as.numeric(v$STD_Genotype))),
    share_not_via_smoking = as.numeric(r$STD_Genotype) / rgm["LC", "COPD"])
}
summ <- rbindlist(summ)
fwrite(summ, "results/gsem_summary.tsv", sep = "\t")
cat("\nTotal LC-COPD rg (Genomic SEM LDSC step):", round(rgm["LC", "COPD"], 4), "\n"); print(summ)
