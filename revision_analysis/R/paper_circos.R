# Circos gaya paper (diadaptasi dari circosdif.r milik penulis; bug variabel 'df' yang tidak terdefinisi diperbaiki)
# Lintasan: ideogram -> dAF SNP kandidat STM -> dAF SNP kandidat PTM -> F_ST window; Venn jumlah SNP di tengah
# Argumen: daf_STM.bed daf_PTM.bed fst_windows.bed genome_file counts_tsv out_png [label_STM] [label_PTM]
#   daf_*.bed: chr start end dAF ...   fst_windows.bed: chr start end weighted_fst
#   genome_file: chr length            counts_tsv: baris STM_only, PTM_only, shared (kolom: item value)
args <- commandArgs(TRUE)
fS <- args[1]; fP <- args[2]; fF <- args[3]; gf <- args[4]; cf <- args[5]; out <- args[6]
labS <- ifelse(length(args) >= 7, args[7], "STM"); labP <- ifelse(length(args) >= 8, args[8], "PTM")
suppressPackageStartupMessages(library(circlize))

chr_order <- as.character(1:29)
gen <- read.table(gf, stringsAsFactors = FALSE); names(gen) <- c("chr", "len")
gen$chr <- sub("^chr", "", gen$chr); gen <- gen[gen$chr %in% chr_order, ]
len_map <- setNames(as.numeric(gen$len), paste0("chr", gen$chr))
rd <- function(f, cols) {
  if (!file.exists(f) || file.info(f)$size == 0) return(NULL)
  x <- read.table(f, stringsAsFactors = FALSE)[, 1:4]; names(x) <- cols
  x$chr <- paste0("chr", sub("^chr", "", x$chr)); x <- x[x$chr %in% names(len_map), ]
  x$start_n <- x$start / len_map[x$chr]; x$end_n <- x$end / len_map[x$chr]; x
}
mS <- rd(fS, c("chr", "start", "end", "v")); mP <- rd(fP, c("chr", "start", "end", "v")); fs <- rd(fF, c("chr", "start", "end", "v"))
if (!is.null(mP)) mP$v <- abs(mP$v)       # dAF PTM bertanda negatif -> tampilkan besarnya
thr <- function(x) if (is.null(x) || !nrow(x)) NA else min(x$v, na.rm = TRUE)   # ambang = nilai terkecil di ekor top 1%
tS <- thr(mS); tP <- thr(mP); tF <- if (!is.null(fs)) quantile(fs$v, 0.99, na.rm = TRUE) else NA

cn <- read.delim(cf, stringsAsFactors = FALSE, header = TRUE)
getc <- function(k) { v <- cn[[2]][cn[[1]] == k]; if (length(v)) as.numeric(v[1]) else NA }
nS <- getc("STM_only"); nP <- getc("PTM_only"); nSh <- getc("shared")

genome_df <- data.frame(chr = paste0("chr", chr_order), start = 0, end = 1)
genome_df <- genome_df[genome_df$chr %in% names(len_map), ]

draw <- function() {
  circos.clear()
  circos.par(start.degree = 90, gap.degree = 1, track.margin = c(0.01, 0.01), cell.padding = c(0, 0, 0, 0))
  circos.initialize(factors = genome_df$chr, xlim = as.matrix(genome_df[, c("start", "end")]))
  circos.trackPlotRegion(ylim = c(0, 1), track.height = 0.08, bg.border = "#cfcfcf", panel.fun = function(x, y) {
    xl <- CELL_META$xlim
    circos.rect(xl[1], 0, xl[2], 1, col = "#f5f5f5", border = "#cfcfcf")
    circos.text(mean(xl), 0.5, paste("Chr", sub("^chr", "", CELL_META$sector.index)), facing = "inside", niceFacing = FALSE, cex = 0.8)
  })
  pts <- function(x, col, t) {
    if (is.null(x) || !nrow(x)) { circos.trackPlotRegion(ylim = c(0, 1), track.height = 0.10, bg.border = "#cfcfcf"); return(invisible()) }
    circos.genomicTrackPlotRegion(x[, c("chr", "start_n", "end_n", "v")], ylim = c(0, 1), track.height = 0.10, bg.border = "#cfcfcf",
      panel.fun = function(region, value, ...) {
        circos.genomicPoints(region, value, col = col, pch = 16, cex = 0.35)
        if (is.finite(t)) circos.lines(CELL_META$xlim, c(t, t), col = "#2ecc71", lwd = 0.5)
      })
  }
  pts(mS, rgb(230, 75, 53, 120, maxColorValue = 255), tS)
  pts(mP, rgb(77, 187, 213, 120, maxColorValue = 255), tP)
  if (!is.null(fs) && nrow(fs)) {
    circos.genomicTrackPlotRegion(fs[, c("chr", "start_n", "end_n", "v")], ylim = c(min(0, min(fs$v, na.rm = TRUE)), max(fs$v, na.rm = TRUE)),
      track.height = 0.10, bg.border = "#cfcfcf", panel.fun = function(region, value, ...) {
        circos.genomicLines(region, value, col = "#2c3e50", lwd = 1)
        if (is.finite(tF)) circos.lines(CELL_META$xlim, c(tF, tF), col = "#2ecc71", lwd = 0.5)
      })
  }
  # Venn di tengah (grid, tanpa paket tambahan)
  vp <- grid::viewport(x = 0.5, y = 0.5, width = 0.34, height = 0.34)
  grid::pushViewport(vp)
  grid::grid.circle(x = c(0.37, 0.63), y = 0.5, r = 0.3, gp = grid::gpar(fill = c(grDevices::adjustcolor("green", 0.4), grDevices::adjustcolor("blue", 0.4)), col = "black"))
  fmt <- function(v) if (is.na(v)) "NA" else format(v, big.mark = ",")
  grid::grid.text(fmt(nS), x = 0.2, y = 0.5, gp = grid::gpar(fontsize = 9))
  grid::grid.text(fmt(nSh), x = 0.5, y = 0.5, gp = grid::gpar(fontsize = 9))
  grid::grid.text(fmt(nP), x = 0.8, y = 0.5, gp = grid::gpar(fontsize = 9))
  grid::grid.text(labS, x = 0.3, y = 0.88, gp = grid::gpar(fontsize = 11, fontface = "bold"))
  grid::grid.text(labP, x = 0.7, y = 0.88, gp = grid::gpar(fontsize = 11, fontface = "bold"))
  grid::popViewport()
  circos.clear()
}
png(out, width = 4000, height = 4000, res = 600); draw(); dev.off()
pdf(sub("\\.png$", ".pdf", out), width = 7, height = 7); draw(); dev.off()
cat(sprintf("selesai: %s | titik STM=%s PTM=%s window FST=%s | ambang dAF STM=%.3f PTM=%.3f FST=%.3f\n", out,
            if (is.null(mS)) 0 else nrow(mS), if (is.null(mP)) 0 else nrow(mP), if (is.null(fs)) 0 else nrow(fs), tS, tP, tF))
