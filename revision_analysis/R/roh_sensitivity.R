# Sensitivitas F_ROH terhadap parameter ROH: rata-rata per kelompok, uji Mann-Whitney, korelasi Spearman dengan set default
# Argumen: per_individual.tsv sample_info out_prefix
args <- commandArgs(TRUE)
x <- read.delim(args[1], stringsAsFactors = FALSE); si <- read.delim(args[2], stringsAsFactors = FALSE); out <- args[3]
x$group <- si$group[match(x$ID, si$ID)]
x <- x[x$group %in% c("STM", "PTM"), ]
sets <- unique(x$set); ref <- sets[1]
r <- do.call(rbind, lapply(sets, function(s) {
  y <- x[x$set == s, ]; a <- y$FROH[y$group == "STM"]; b <- y$FROH[y$group == "PTM"]
  d0 <- x[x$set == ref, ]; m <- merge(y, d0, by = "ID")
  data.frame(parameter_set = s,
             FROH_STM = sprintf("%.4f ± %.4f", mean(a), sd(a)), FROH_PTM = sprintf("%.4f ± %.4f", mean(b), sd(b)),
             nROH_STM = round(mean(y$n_ROH[y$group == "STM"]), 1), nROH_PTM = round(mean(y$n_ROH[y$group == "PTM"]), 1),
             mann_whitney_p = signif(suppressWarnings(wilcox.test(a, b))$p.value, 3),
             PTM_gt_STM = mean(b) > mean(a),
             spearman_rho_vs_default = round(suppressWarnings(cor(m$FROH.x, m$FROH.y, method = "spearman")), 3))
}))
write.table(r, paste0(out, "_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(r)
