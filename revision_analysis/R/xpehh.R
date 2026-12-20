# XP-EHH STM vs PTM dengan rehh (haplotipe hasil phasing Beagle, tidak dipolarisasi)
# Argumen: phased_dir outdir threads
# Positif XPEHH_STM_PTM = haplotipe lebih panjang di STM; negatif = lebih panjang di PTM
args <- commandArgs(TRUE); P <- args[1]; D <- args[2]; th <- as.integer(args[3])
suppressPackageStartupMessages(library(rehh))
options(scipen = 99)  # koordinat BED jangan jadi 1e+05 (bedtools menolak)
Z_THR <- 2.5          # |XP-EHH terstandar| untuk marker ekstrem
WIN <- 1e5; OVL <- 5e4; MIN_EXTR <- 3

files <- list.files(P, pattern = "^STM\\.chr.*\\.vcf\\.gz$")
chrs <- sub("^STM\\.chr(.*)\\.vcf\\.gz$", "\\1", files)
chrs <- chrs[order(as.integer(chrs))]
scan <- function(pop) do.call(rbind, lapply(chrs, function(c) {
  # fread butuh R.utils untuk .gz (tidak bisa dipasang di server) -> zcat ke file sementara
  tf <- tempfile(fileext = ".vcf"); on.exit(unlink(tf))
  stopifnot(system2("zcat", shQuote(file.path(P, sprintf("%s.chr%s.vcf.gz", pop, c))), stdout = tf) == 0)
  hh <- data2haplohh(hap_file = tf, polarize_vcf = FALSE, vcf_reader = "data.table", verbose = FALSE)
  unlink(tf)
  s <- scan_hh(hh, polarized = FALSE, threads = th); s$CHR <- c; s
}))
sS <- scan("STM"); sP <- scan("PTM")
xp <- ies2xpehh(sS, sP, popname1 = "STM", popname2 = "PTM", include_freq = TRUE)
names(xp)[names(xp) == grep("^XPEHH", names(xp), value = TRUE)] <- "XPEHH"
f <- gzfile(file.path(D, "xpehh_all.tsv.gz"), "w"); write.table(xp, f, sep = "\t", quote = FALSE, row.names = FALSE); close(f)

cand <- function(sc, lab) {
  s <- sc[, c("CHR", "POSITION", "XPEHH")]
  if (lab == "PTM") s$XPEHH <- -s$XPEHH
  cr <- calc_candidate_regions(s, threshold = Z_THR, pval = FALSE, ignore_sign = FALSE,
                               window_size = WIN, overlap = OVL, min_n_extr_mrk = MIN_EXTR, join_neighbors = TRUE)
  if (is.null(cr) || nrow(cr) == 0) { file.create(file.path(D, sprintf("xpehh_regions_%s.bed", lab))); return(0) }
  cr$CHR <- sub("^chr", "", cr$CHR)
  write.table(data.frame(cr$CHR, as.integer(pmax(0, cr$START - 1)), as.integer(cr$END), cr$N_EXTR_MRK, round(cr$MAX_MRK, 3)),
              file.path(D, sprintf("xpehh_regions_%s.bed", lab)), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  write.table(cr, file.path(D, sprintf("xpehh_regions_%s.tsv", lab)), sep = "\t", quote = FALSE, row.names = FALSE)
  nrow(cr)
}
nS <- cand(xp, "STM"); nP <- cand(xp, "PTM")
sm <- data.frame(item = c("markers", "markers_XPEHH>+2.5 (STM)", "markers_XPEHH<-2.5 (PTM)", "markers_-log10p>=4",
                          "candidate_regions_STM", "candidate_regions_PTM", "window_bp", "min_extreme_markers"),
                 value = c(nrow(xp), sum(xp$XPEHH > Z_THR, na.rm = TRUE), sum(xp$XPEHH < -Z_THR, na.rm = TRUE),
                           sum(xp$LOGPVALUE >= 4, na.rm = TRUE), nS, nP, WIN, MIN_EXTR))
write.table(sm, file.path(D, "xpehh_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(sm)

if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  xp$chr <- as.integer(sub("^chr", "", xp$CHR)); xp <- xp[order(xp$chr, xp$POSITION), ]
  len <- tapply(xp$POSITION, xp$chr, max); off <- c(0, cumsum(as.numeric(len))[-length(len)]); names(off) <- names(len)
  xp$x <- xp$POSITION + off[as.character(xp$chr)]; ctr <- tapply(xp$x, xp$chr, function(v) mean(range(v)))
  p <- ggplot(xp, aes(x, XPEHH, colour = factor(chr %% 2))) + geom_point(size = .2) +
    geom_hline(yintercept = c(-Z_THR, Z_THR), linetype = 2, colour = "red") +
    scale_colour_manual(values = c("grey30", "grey65"), guide = "none") +
    scale_x_continuous(breaks = ctr, labels = names(ctr)) +
    labs(x = "Chromosome", y = "XP-EHH (STM vs PTM)", caption = "positive: longer haplotypes in STM; negative: in PTM") + theme_bw(base_size = 10)
  ggsave(file.path(D, "xpehh_manhattan.png"), p, width = 11, height = 3.5, dpi = 300)
}
