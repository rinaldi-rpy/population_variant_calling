# Plot QC per VCF: densitas SNP per 1 Mb, jumlah SNP per kromosom, histogram QUAL & DP
# Argumen: dir (17_vcfqc)
args <- commandArgs(TRUE); D <- args[1]
if (!requireNamespace("ggplot2", quietly = TRUE)) quit(save = "no")
library(ggplot2)
den <- read.table(file.path(D, "density_1Mb_all.tsv"), sep = "\t", col.names = c("dataset", "chr", "start", "end", "n"))
den <- den[grepl("^[0-9]+$", den$chr), ]; den$chr <- factor(as.integer(den$chr), levels = 1:29)

p <- ggplot(den, aes(start / 1e6, chr, fill = n)) + geom_tile(height = .8) + facet_wrap(~dataset, ncol = 2) +
  scale_fill_viridis_c(name = "SNPs / Mb", trans = "sqrt") + scale_y_discrete(limits = rev) +
  labs(x = "Position (Mb)", y = "Chromosome", title = "SNP density (1-Mb windows)") + theme_bw(base_size = 8)
ggsave(file.path(D, "snp_density_1Mb.png"), p, width = 11, height = 3 + 2.2 * ceiling(length(unique(den$dataset)) / 2), dpi = 300)

pc <- read.table(file.path(D, "snps_per_chrom_long.tsv"), sep = "\t", col.names = c("dataset", "chr", "n"))
pc <- pc[grepl("^[0-9]+$", pc$chr), ]; pc$chr <- factor(as.integer(pc$chr), levels = 1:29)
p <- ggplot(pc, aes(chr, n / 1e3, fill = dataset)) + geom_col(position = "dodge") +
  labs(x = "Chromosome", y = "SNPs (x1000)", fill = NULL) + theme_bw(base_size = 9) + theme(legend.position = "bottom")
ggsave(file.path(D, "snps_per_chromosome.png"), p, width = 11, height = 4.5, dpi = 300)

if (file.exists(file.path(D, "hist_all.tsv")) && file.info(file.path(D, "hist_all.tsv"))$size > 0) {
  h <- read.table(file.path(D, "hist_all.tsv"), sep = "\t", col.names = c("dataset", "metric", "value", "n"))
  for (m in unique(h$metric)) {
    x <- h[h$metric == m, ]; lim <- if (m == "QUAL") 2000 else 500
    x <- x[x$value <= lim, ]
    p <- ggplot(x, aes(value, n, colour = dataset)) + geom_line() +
      geom_vline(xintercept = if (m == "QUAL") 20 else 4, linetype = 2) +
      labs(x = if (m == "QUAL") "QUAL" else "Site depth (INFO/DP)", y = "SNPs", colour = NULL,
           caption = paste("dashed line: filter threshold; x-axis truncated at", lim)) + theme_bw(base_size = 9)
    ggsave(file.path(D, paste0("hist_", m, ".png")), p, width = 7, height = 4, dpi = 300)
  }
}
cat("selesai\n")

# QC per sampel per tahap: heterozigositas, missing, kedalaman
ps <- file.path(D, "per_sample_qc_all.tsv")
if (file.exists(ps)) {
  x <- read.delim(ps, stringsAsFactors = FALSE)
  if (nrow(x)) {
    lx <- rbind(data.frame(x[, c("dataset", "sample", "group")], metric = "Heterozygosity rate", value = x$het_rate),
                data.frame(x[, c("dataset", "sample", "group")], metric = "Missing rate", value = x$missing_rate),
                data.frame(x[, c("dataset", "sample", "group")], metric = "Mean depth", value = as.numeric(x$mean_depth)))
    p <- ggplot(lx, aes(value, dataset, colour = group)) + geom_jitter(height = .15, size = 1.2, alpha = .8) +
      facet_wrap(~metric, scales = "free_x") + scale_y_discrete(limits = rev) +
      labs(x = NULL, y = NULL, colour = NULL, title = "Per-sample QC at each stage") + theme_bw(base_size = 8)
    ggsave(file.path(D, "per_sample_qc.png"), p, width = 12, height = 1.5 + .35 * length(unique(lx$dataset)), dpi = 300)
  }
}
