# Perbandingan ROH PLINK (tanpa pruning) vs bcftools roh (HMM): ringkasan per kelompok + korelasi per individu
# Argumen: plink_per_individual.tsv bcftools_per_individual.tsv outdir
args <- commandArgs(TRUE); D <- args[3]
a <- read.delim(args[1], stringsAsFactors = FALSE); b <- read.delim(args[2], stringsAsFactors = FALSE)
m <- merge(a, b, by = c("ID", "group"), suffixes = c("_plink", "_bcftools"))
short_id <- function(x) sub("_FKDN[0-9].*$", "", x)
msd <- function(v, d = 4) sprintf(paste0("%.", d, "f ± %.", d, "f"), mean(v, na.rm = TRUE), sd(v, na.rm = TRUE))
mw <- function(v, g) signif(suppressWarnings(wilcox.test(v[g == "STM"], v[g == "PTM"]))$p.value, 3)
vars <- c(n_ROH = "Number of ROH per animal", total_Mb = "Total ROH length (Mb)", FROH_ge0.3 = "F_ROH (>= 0.3 Mb)",
          FROH_ge1 = "F_ROH (>= 1 Mb)", FROH_ge2 = "F_ROH (>= 2 Mb)", FROH_ge4 = "F_ROH (>= 4 Mb)")
res <- do.call(rbind, lapply(names(vars), function(v) {
  p <- m[[paste0(v, "_plink")]]; q <- m[[paste0(v, "_bcftools")]]; g <- m$group; d <- if (v == "n_ROH") 1 else 4
  data.frame(metric = vars[[v]],
             PLINK_STM = msd(p[g == "STM"], d), PLINK_PTM = msd(p[g == "PTM"], d), PLINK_MannWhitney_p = mw(p, g),
             bcftools_STM = msd(q[g == "STM"], d), bcftools_PTM = msd(q[g == "PTM"], d), bcftools_MannWhitney_p = mw(q, g),
             spearman_rho_per_animal = if (sd(p) > 0 && sd(q) > 0) round(cor(p, q, method = "spearman"), 3) else NA)
}))
write.table(res, file.path(D, "TableS_ROH_plink_vs_bcftools.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(m[, c("ID", "group", "n_ROH_plink", "n_ROH_bcftools", "FROH_ge0.3_plink", "FROH_ge0.3_bcftools")],
            file.path(D, "ROH_plink_vs_bcftools_per_individual.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  m$label <- short_id(m$ID)
  rep_ <- if (requireNamespace("ggrepel", quietly = TRUE)) ggrepel::geom_text_repel(aes(label = label), size = 2.6, show.legend = FALSE)
          else geom_text(aes(label = label), size = 2.6, vjust = -0.8, show.legend = FALSE)
  p <- ggplot(m, aes(FROH_ge0.3_plink, FROH_ge0.3_bcftools, colour = group, shape = group)) +
    geom_abline(linetype = 2, colour = "grey50") + geom_point(size = 2.5) + rep_ +
    scale_shape_manual(values = c(STM = 3, PTM = 0)) +
    labs(x = expression(F[ROH] ~ "PLINK (no LD pruning)"), y = expression(F[ROH] ~ "bcftools roh (HMM)"), colour = NULL, shape = NULL,
         title = sprintf("Per-animal F_ROH: PLINK vs bcftools roh (Spearman rho = %.2f)",
                         cor(m$FROH_ge0.3_plink, m$FROH_ge0.3_bcftools, method = "spearman"))) + theme_bw()
  ggsave(file.path(D, "FigureS_ROH_plink_vs_bcftools.png"), p, width = 6.5, height = 5.5, dpi = 600)
}
print(res)
