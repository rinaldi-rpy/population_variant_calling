# Effect of sex on per-animal metrics (n = 20); sex from the authors' sampling records
R <- "revision_out_main/"
s <- function(x) sub("_FKDN.*", "", x)
sx <- read.delim("revision_analysis/data/sex_main.tsv"); sx$ID <- s(sx$ID)
dp <- read.delim(paste0(R, "01_bamqc/per_sample_depth_best.tsv")); dp$ID <- s(dp$ID)
ro <- read.delim(paste0(R, "10_roh/roh_HQ_per_individual.tsv")); ro$ID <- s(ro$ID)
ho <- read.delim(paste0(R, "06_diversity/individual_heterozygosity.tsv")); ho$ID <- s(ho$ID)
pc <- read.table(paste0(R, "04_structure/pca_madura.eigenvec"))[, c(1, 3, 4)]; names(pc) <- c("ID", "PC1", "PC2"); pc$ID <- s(pc$ID)
d <- Reduce(function(a, b) merge(a, b, by = "ID"), list(sx[, c("ID", "group", "sex")], dp[, c("ID", "mean_DP")],
     ro[, c("ID", "FROH_ge0.3")], ho[, c("ID", "Ho_ind")], pc))
stopifnot(nrow(d) == 20)
d$ldp <- log10(d$mean_DP)
f <- function(v) sprintf("%.3f", v)
out <- do.call(rbind, lapply(list(c("FROH_ge0.3", "F_ROH (ROH >= 0.3 Mb)"), c("Ho_ind", "Observed heterozygosity"),
                                  c("PC1", "Madura PC1"), c("PC2", "Madura PC2")), function(m) {
  y <- d[[m[1]]]
  data.frame(metric = m[2], mean_males = signif(mean(y[d$sex == "M"]), 3), mean_females = signif(mean(y[d$sex == "F"]), 3),
             MannWhitney_P_males_vs_females = f(wilcox.test(y ~ d$sex, exact = TRUE)$p.value),
             P_sex_given_group = f(anova(lm(y ~ group + sex, d))["sex", "Pr(>F)"]),
             P_sex_given_group_and_depth = f(anova(lm(y ~ group + ldp + sex, d))["sex", "Pr(>F)"]))
}))
print(table(d$group, d$sex)); print(out)
fp <- fisher.test(table(d$group, d$sex))$p.value
out <- rbind(out, data.frame(metric = "sex x group (STM 4 M/7 F; PTM 4 M/5 F), Fisher exact test", mean_males = NA, mean_females = NA,
             MannWhitney_P_males_vs_females = f(fp), P_sex_given_group = NA, P_sex_given_group_and_depth = NA))
write.table(out, paste0(R, "21_sensitivity/sex_effects.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
