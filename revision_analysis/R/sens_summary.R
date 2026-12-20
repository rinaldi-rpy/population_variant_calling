# Ringkasan analisis sensitivitas: (1) ketimpangan coverage STM vs PTM, (2) tanpa hewan ber-coverage rendah
# - korelasi kedalaman vs heterozigositas & F_ROH di dalam kelompok + model metric ~ group + depth
# - perbandingan utama vs genotipe DP>=8 vs tanpa hewan coverage rendah: Ho individu, F_ROH, top window F_ST, SNP spesifik
# Argumen: OUTDIR
args <- commandArgs(TRUE); O <- args[1]; D <- file.path(O, "21_sensitivity")
suppressPackageStartupMessages(library(ggplot2))
rd <- function(f) if (file.exists(f) && file.info(f)$size > 0) read.delim(f, stringsAsFactors = FALSE, check.names = FALSE) else NULL
msd <- function(x) { x <- x[is.finite(x)]; if (!length(x)) "NA" else sprintf("%.4f ± %.4f", mean(x), sd(x)) }
mw <- function(a, b) if (sum(is.finite(a)) > 1 && sum(is.finite(b)) > 1) signif(suppressWarnings(wilcox.test(a, b))$p.value, 3) else NA

dp  <- { b <- rd(file.path(O, "01_bamqc/per_sample_depth_best.tsv")); if (is.null(b)) rd(file.path(O, "01_bamqc/per_sample_depth_from_VCF.tsv")) else b }
het <- rd(file.path(O, "06_diversity/individual_heterozygosity.tsv"))
roh <- rd(file.path(O, "10_roh/roh_HQ_per_individual.tsv"))

# ---------- (1a) kedalaman vs metrik per individu ----------
res <- NULL; long <- NULL
if (!is.null(dp)) {
  add <- function(df, idc, val, name) {
    if (is.null(df)) return()
    x <- data.frame(ID = df[[idc]], value = as.numeric(df[[val]]))
    x$depth <- as.numeric(dp$mean_DP[match(x$ID, dp$ID)]); x$group <- dp$group[match(x$ID, dp$ID)]
    x <- x[is.finite(x$depth) & x$group %in% c("STM", "PTM"), ]
    if (nrow(x) < 5) return()
    long <<- rbind(long, data.frame(x, metric = name))
    for (g in c("STM", "PTM", "both")) {
      y <- if (g == "both") x else x[x$group == g, ]
      if (nrow(y) < 4) next
      ct <- suppressWarnings(cor.test(y$depth, y$value, method = "spearman"))
      res <<- rbind(res, data.frame(metric = name, group = g, n = nrow(y), spearman_rho = round(ct$estimate, 3), p = signif(ct$p.value, 3), note = ""))
    }
    f <- lm(value ~ group + depth, data = x); co <- summary(f)$coefficients
    res <<- rbind(res, data.frame(metric = name, group = "model: metric ~ group + depth", n = nrow(x),
      spearman_rho = NA, p = signif(co["depth", 4], 3),
      note = sprintf("group effect after depth adjustment p = %s", signif(co[grep("^group", rownames(co)), 4], 3))))
  }
  add(het, "ID", "Ho_ind", "Observed heterozygosity (Ho)")
  add(het, "ID", "F_hom", "Inbreeding F (plink --het)")
  add(roh, "ID", "FROH_ge0.3", "F_ROH")
  add(roh, "ID", "n_ROH", "Number of ROH")
}
if (!is.null(res)) write.table(res, file.path(D, "depth_vs_metrics.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
if (!is.null(long)) {
  long$label <- sub("_FKDN[0-9].*$", "", long$ID)   # ID pendek (HL98, BW1)
  lab_layer <- if (requireNamespace("ggrepel", quietly = TRUE)) ggrepel::geom_text_repel(aes(label = label), size = 2.3, max.overlaps = Inf, seed = 1)
               else geom_text(aes(label = label), size = 2.3, vjust = -0.7)
  p <- ggplot(long, aes(depth, value, shape = group)) + geom_point(size = 2.2) + lab_layer + scale_x_log10() +
    geom_smooth(aes(linetype = group), method = "lm", se = FALSE, colour = "black", linewidth = 0.5) +
    scale_shape_manual(values = c(STM = 3, PTM = 0)) + facet_wrap(~metric, scales = "free_y") +
    labs(x = "Mean sequencing depth (x, log scale; Qualimap if available)", y = NULL, shape = NULL, linetype = NULL,
         title = "Per-animal metrics versus sequencing depth") + theme_bw(base_size = 10)
  ggsave(file.path(D, "FigureS_depth_vs_metrics.png"), p, width = 9, height = 6, dpi = 600)
}

# ---------- (1b/2) utama vs DP>=8 vs tanpa coverage rendah ----------
cmp <- NULL
addc <- function(analysis, metric, main, dp8, nolow, note = "") cmp <<- rbind(cmp, data.frame(analysis, metric, main = main, genotype_DPmin = dp8, without_low_coverage = nolow, note))
grpstat <- function(df, idc, val, keep = NULL, grp = NULL) {
  if (is.null(df)) return(c("NA", "NA", NA))
  g <- if (!is.null(grp)) grp[match(df[[idc]], grp$ID), "group"] else df$group
  x <- as.numeric(df[[val]]); if (!is.null(keep)) { k <- df[[idc]] %in% keep; x <- x[k]; g <- g[k] }
  c(msd(x[g == "STM"]), msd(x[g == "PTM"]), mw(x[g == "STM"], x[g == "PTM"]))
}
keep_nl <- if (file.exists(file.path(D, "samples_without_low_coverage.txt"))) readLines(file.path(D, "samples_without_low_coverage.txt")) else NULL
het8 <- rd(file.path(D, "dp8_individual_heterozygosity.tsv"))
roh8 <- rd(file.path(D, "dp8_roh_per_individual.tsv"))
for (v in list(c("Ho_ind", "Ho per animal"), c("F_hom", "F (plink --het)"))) {
  a <- grpstat(het, "ID", v[1]); b <- grpstat(het8, "ID", v[1]); c <- grpstat(het, "ID", v[1], keep_nl)
  addc("Heterozygosity", paste(v[2], "STM"), a[1], b[1], c[1]); addc("Heterozygosity", paste(v[2], "PTM"), a[2], b[2], c[2])
  addc("Heterozygosity", paste(v[2], "Mann-Whitney p"), a[3], b[3], c[3])
}
for (v in list(c("FROH_ge0.3", "F_ROH"), c("n_ROH", "nROH"))) {
  a <- grpstat(roh, "ID", v[1]); b <- grpstat(roh8, "ID", v[1]); c <- grpstat(roh, "ID", v[1], keep_nl)
  addc("ROH", paste(v[2], "STM"), a[1], b[1], c[1]); addc("ROH", paste(v[2], "PTM"), a[2], b[2], c[2])
  addc("ROH", paste(v[2], "Mann-Whitney p"), a[3], b[3], c[3])
}
fo <- rd(file.path(D, "fst_top_overlap.tsv"))
if (!is.null(fo)) for (i in seq_len(nrow(fo))) addc("F_ST top 1% windows", fo$item[i], fo$main[i], fo$genotype_DPmin[i], fo$without_low_coverage[i], fo$note[i])
pv <- rd(file.path(D, "private_snps_sensitivity.tsv"))
if (!is.null(pv)) for (i in seq_len(nrow(pv))) addc("Population-specific SNPs", pv$item[i], pv$main[i], pv$genotype_DPmin[i], pv$without_low_coverage[i], "")
if (!is.null(cmp)) write.table(cmp, file.path(D, "TableS_sensitivity_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(res); print(cmp)
