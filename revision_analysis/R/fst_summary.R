# Distribusi F_ST window, ambang top 1%, null model permutasi, Manhattan & histogram
# Argumen: dir(07_fst) min_snp top_frac
args <- commandArgs(TRUE); D <- args[1]; m <- as.numeric(args[2]); top <- as.numeric(args[3])
fp <- function(...) file.path(D, ...)
w <- read.table(fp("fst_STM_PTM.windowed.weir.fst"), header = TRUE, stringsAsFactors = FALSE)
w <- w[w$N_VARIANTS >= m, ]
x <- w$WEIGHTED_FST
thr <- quantile(x, 1 - top, type = 1)
w$ZFST <- (x - mean(x)) / sd(x)
qs <- quantile(x, c(.5, .9, .95, .99, .995, .999))
dist <- data.frame(statistic = c("n_windows", "SNPs_per_window_median", "mean", "sd", "median", "q90", "q95", "q99", "q99.5", "q99.9",
                                 "max", "threshold_top", "n_top_windows", "ZFST_at_threshold", "n_windows_negative_FST"),
                   value = c(nrow(w), median(w$N_VARIANTS), mean(x), sd(x), qs[1], qs[2], qs[3], qs[4], qs[5], qs[6],
                             max(x), thr, sum(x >= thr), (thr - mean(x)) / sd(x), sum(x < 0)))
# jackknife per kromosom (delete-one-chromosome) untuk SE & 95% CI F_ST genom-wide (rata-rata window)
chrs <- unique(w$CHROM); g <- length(chrs)
jk <- sapply(chrs, function(c) mean(x[w$CHROM != c]))
jse <- sqrt((g - 1) / g * sum((jk - mean(jk))^2))
dist <- rbind(dist, data.frame(statistic = c("genomewide_mean_window_FST_jackknife_SE", "genomewide_mean_window_FST_95CI_low",
                                             "genomewide_mean_window_FST_95CI_high"),
                               value = c(jse, mean(x) - 1.96 * jse, mean(x) + 1.96 * jse)))
dist$value <- signif(dist$value, 5)
write.table(dist, fp("fst_distribution.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

if (file.exists(fp("permutation_null.tsv"))) {
  pn <- read.delim(fp("permutation_null.tsv"))
  gw <- quantile(pn$max, .95, na.rm = TRUE)
  ps <- data.frame(statistic = c("n_permutations", "observed_threshold_top", "perm_threshold_top_mean", "perm_threshold_top_95pct",
                                 "p_observed_threshold_vs_perm", "observed_max", "perm_max_mean", "genomewide_cutoff_95pct_of_perm_max",
                                 "p_observed_max_vs_perm_max", "n_windows_above_genomewide_cutoff"),
                   value = c(nrow(pn), thr, mean(pn$q_top), quantile(pn$q_top, .95),
                             (sum(pn$q_top >= thr) + 1) / (nrow(pn) + 1), max(x), mean(pn$max), gw,
                             (sum(pn$max >= max(x)) + 1) / (nrow(pn) + 1), sum(x >= gw)))
  ps$value <- signif(ps$value, 5)
  write.table(ps, fp("permutation_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  w$above_perm_genomewide <- x >= gw
  print(ps)
}
w$top <- x >= thr
write.table(w, fp("fst_windows_filtered.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  w$chr <- as.integer(sub("^chr", "", w$CHROM)); w <- w[order(w$chr, w$BIN_START), ]
  len <- tapply(w$BIN_END, w$chr, max); off <- c(0, cumsum(as.numeric(len))[-length(len)]); names(off) <- names(len)
  w$x <- w$BIN_START + off[as.character(w$chr)]
  ctr <- tapply(w$x, w$chr, function(v) mean(range(v)))
  p <- ggplot(w, aes(x, WEIGHTED_FST, colour = factor(chr %% 2))) + geom_point(size = .3) +
    geom_hline(yintercept = thr, linetype = 2, colour = "red") +
    { if (!is.null(w$above_perm_genomewide)) geom_hline(yintercept = gw, linetype = 3) } +
    scale_colour_manual(values = c("grey30", "grey65"), guide = "none") +
    scale_x_continuous(breaks = ctr, labels = names(ctr)) +
    labs(x = "Chromosome", y = expression(Weighted ~ F[ST] ~ "(40-kb windows)"),
         caption = sprintf("dashed: top %.0f%% threshold = %.3f", top * 100, thr)) + theme_bw(base_size = 10)
  ggsave(fp("fst_manhattan.png"), p, width = 11, height = 3.5, dpi = 300)
  ggsave(fp("fst_manhattan.pdf"), p, width = 11, height = 3.5)
  p <- ggplot(w, aes(WEIGHTED_FST)) + geom_histogram(bins = 100, fill = "grey60") +
    geom_vline(xintercept = thr, colour = "red", linetype = 2) +
    labs(x = expression(Weighted ~ F[ST]), y = "Windows") + theme_bw()
  ggsave(fp("fst_histogram.png"), p, width = 5.5, height = 3.5, dpi = 300)
}
print(dist)
