# Gambar suplemen evaluasi liftover B. indicus (ARS-UCD1.2 -> ARS-UCD2.0), theme_bw seperti gambar paper
# A: jumlah varian per kromosom sebelum vs sesudah | B: retensi per kelas MAF | C: status alel | D: pergeseran posisi
# Argumen: liftover_eval_dir
args <- commandArgs(TRUE); D <- args[1]
suppressPackageStartupMessages(library(ggplot2))
rd <- function(f) { f <- file.path(D, f); if (file.exists(f) && file.info(f)$size > 0) read.delim(f, stringsAsFactors = FALSE, check.names = FALSE) else NULL }
pc <- rd("liftover_per_chrom.tsv"); pm <- rd("liftover_by_maf.tsv"); sm <- rd("liftover_summary.tsv"); sh <- rd("liftover_shift.tsv")
th <- theme_bw(base_size = 10) + theme(plot.title = element_text(face = "bold"))
ps <- list()
if (!is.null(pc)) {
  pc <- pc[grepl("^(chr)?[0-9]+$", pc$chr), ]; pc$chr <- factor(sub("^chr", "", pc$chr), levels = as.character(1:29))
  l <- rbind(data.frame(chr = pc$chr, set = "ARS-UCD1.2 (before)", n = pc$pre), data.frame(chr = pc$chr, set = "ARS-UCD2.0 (after)", n = pc$lifted))
  ps$A <- ggplot(l, aes(chr, n / 1e3, fill = set)) + geom_col(position = "dodge", width = 0.8) +
    scale_fill_manual(values = c("grey60", "#2c7fb8")) + labs(x = "Chromosome", y = "Variants (x1000)", fill = NULL,
    title = sprintf("A. Variants per chromosome (retained %.2f%%)", 100 * sum(pc$lifted) / sum(pc$pre))) + th + theme(legend.position = "top")
}
if (!is.null(pm)) {
  pm$cls <- factor(pm[[1]], levels = pm[[1]])
  ps$B <- ggplot(pm, aes(cls, pct_lifted)) + geom_col(fill = "#2c7fb8", width = 0.7) +
    geom_text(aes(label = sprintf("%.1f%%", pct_lifted)), vjust = -0.3, size = 3) + coord_cartesian(ylim = c(0, 105)) +
    labs(x = "MAF class in the 15 B. indicus", y = "Retained (%)", title = "B. Retention by allele frequency") + th
}
if (!is.null(sm)) {
  g <- function(k) { v <- suppressWarnings(as.numeric(sm$value[trimws(sm$metric) == k])); if (length(v)) v[1] else 0 }
  al <- data.frame(status = c("Identical REF/ALT", "REF/ALT swapped", "Strand-flipped", "Other allele change", "Moved chromosome"),
                   n = c(g("alleles_identical"), g("alleles_swapped_REF_ALT"), g("alleles_strand_flipped(complement)"),
                         g("alleles_changed_other"), g("moved_to_other_chromosome")))
  al$status <- factor(al$status, levels = al$status)
  disc <- g("genotypes_changed_DISCORDANT") + g("swapped_genotypes_NOT_recoded_DISCORDANT")
  ps$C <- ggplot(al, aes(status, n)) + geom_col(fill = c("#2c7fb8", "#fdae61", "#d7191c", "#d7191c", "grey50"), width = 0.7) +
    geom_text(aes(label = format(n, big.mark = ",")), vjust = -0.3, size = 3) + scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(x = NULL, y = "Lifted variants", title = "C. Allele status after liftover",
         caption = sprintf("Genotypes not consistently recoded: %s", format(disc, big.mark = ","))) +
    th + theme(axis.text.x = element_text(angle = 20, hjust = 1))
}
if (!is.null(sh)) {
  a <- aggregate(n ~ shift_bin, sh, sum)
  lv <- c("<-1Mb", "-1Mb..-100kb", "-100kb..-1kb", "-1kb..-1", "0", "1..1kb", "1kb..100kb", "100kb..1Mb", ">1Mb")
  a$shift_bin <- factor(a$shift_bin, levels = lv)
  ps$D <- ggplot(a, aes(shift_bin, n)) + geom_col(fill = "grey40", width = 0.7) + scale_y_log10() +
    labs(x = "Position shift (ARS-UCD2.0 - ARS-UCD1.2)", y = "Variants (log10)", title = "D. Position shift, same chromosome") +
    th + theme(axis.text.x = element_text(angle = 30, hjust = 1))
}
if (!length(ps)) { cat("tidak ada data liftover\n"); quit(save = "no") }
png(file.path(D, "FigureS_liftover.png"), width = 13, height = 9, units = "in", res = 600)
grid::grid.newpage(); grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 2)))
for (i in seq_along(ps)) print(ps[[i]], vp = grid::viewport(layout.pos.row = (i - 1) %/% 2 + 1, layout.pos.col = (i - 1) %% 2 + 1))
dev.off()
cat("selesai:", file.path(D, "FigureS_liftover.png"), "\n")
