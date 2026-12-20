# ROH island gaya paper (diadaptasi dari ROH_detection.r milik penulis)
# - lebar kromosom sama ("equal chromosome width"), hanya window dengan frekuensi >= ambang
# - label gen pada window dengan frekuensi tertinggi per kelompok (gen ENSBTAG tanpa nama dibuang)
# Argumen: freq_STM.bed freq_PTM.bed genes.bed out_prefix threshold window_kb
# freq_*.bed: chr start end n_ind freq   genes.bed: chr start end name gene_id biotype
args <- commandArgs(TRUE)
fS <- args[1]; fP <- args[2]; gb <- args[3]; out <- args[4]; thr <- as.numeric(args[5]); wkb <- args[6]
suppressPackageStartupMessages(library(ggplot2))
has_repel <- requireNamespace("ggrepel", quietly = TRUE)

rd <- function(f, pop) {
  if (!file.exists(f) || file.info(f)$size == 0) return(NULL)
  x <- read.table(f, stringsAsFactors = FALSE)[, 1:5]; names(x) <- c("chr", "start", "end", "n", "freq")
  x$population <- pop; x
}
d <- rbind(rd(fS, "STM"), rd(fP, "PTM"))
d$chr <- suppressWarnings(as.integer(sub("^chr", "", d$chr)))
d <- d[!is.na(d$chr) & d$chr >= 1 & d$chr <= 29 & d$freq >= thr, ]
write.table(d, paste0(out, "_islands_ge", thr, ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
if (!nrow(d)) { cat("tidak ada window >= ambang\n"); quit(save = "no") }

# posisi "equal chromosome width" seperti paper
d <- d[order(d$chr, d$start), ]
d$chr_index <- ave(d$start, d$chr, FUN = seq_along)
max_win <- max(d$chr_index)
d$pos_equal <- (d$chr - 1) * max_win + d$chr_index
axis_df <- aggregate(pos_equal ~ chr, d, mean)

# gen di window frekuensi tertinggi
genes <- if (file.exists(gb) && file.info(gb)$size > 0) read.table(gb, sep = "\t", quote = "", stringsAsFactors = FALSE)[, 1:4] else NULL
if (!is.null(genes)) { names(genes) <- c("chr", "start", "end", "gene"); genes$chr <- suppressWarnings(as.integer(sub("^chr", "", genes$chr))) }
d$gene <- NA_character_
lab <- NULL
for (p in unique(d$population)) {
  i <- which(d$population == p & d$freq == max(d$freq[d$population == p]))
  if (!is.null(genes)) for (k in i) {
    g <- genes$gene[genes$chr == d$chr[k] & genes$start < d$end[k] & genes$end > d$start[k]]
    g <- unique(g[!grepl("^ENSBTAG", g)])
    if (length(g)) d$gene[k] <- paste(g, collapse = ";")
  }
  # satu label per blok window berurutan (kromosom sama, window bersambung); maks. 3 gen per label
  l <- d[i, ]; l <- l[order(l$chr, l$start), ]
  run <- cumsum(c(1, diff(l$chr) != 0 | l$start[-1] > l$end[-nrow(l)]))
  l <- do.call(rbind, lapply(split(l, run), function(z) {
    g <- unique(unlist(strsplit(na.omit(z$gene), ";")))
    if (!length(g)) return(NULL)
    r <- z[ceiling(nrow(z) / 2), ]
    r$gene <- paste0(paste(head(g, 3), collapse = ";"), if (length(g) > 3) sprintf(" (+%d)", length(g) - 3) else "")
    r }))
  lab <- rbind(lab, l)
}
write.table(d, paste0(out, "_islands_with_genes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

title_of <- c(STM = "ROH island distribution: Sonok-type Madura cattle (STM)",
              PTM = "ROH island distribution: Production-type Madura cattle (PTM)")
mkp <- function(p) {
  g <- ggplot(d[d$population == p, ], aes(pos_equal, freq, color = factor(chr %% 2))) +
    geom_point(size = 0.8, alpha = 0.85) +
    scale_x_continuous(breaks = axis_df$pos_equal, labels = axis_df$chr, expand = c(0.01, 0.01)) +
    scale_color_manual(values = c("0" = "#1f77b4", "1" = "#ff7f0e"), guide = "none") +
    labs(x = "Chromosome", y = "ROH frequency", title = title_of[[p]],
         # plotmath (bukan karakter Unicode): tetap benar walau R di server berjalan dengan locale C/non-UTF-8
         caption = bquote(.(wkb) * "-kb windows; ROH islands: frequency" >= .(sprintf("%.0f%%", thr * 100)) ~ "of animals")) +
    theme_bw(base_size = 12) +
    theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          axis.text.x = element_text(size = 9), plot.title = element_text(hjust = 0.5))
  l <- if (!is.null(lab)) lab[lab$population == p, ] else NULL
  if (!is.null(l) && nrow(l)) {
    g <- g + scale_y_continuous(expand = expansion(mult = c(0.05, 0.45))) +
      if (has_repel) ggrepel::geom_text_repel(data = l, aes(label = gene), size = 2.8, color = "black", max.overlaps = Inf,
                                              box.padding = 0.5, nudge_y = 0.06, direction = "both", min.segment.length = 0, seed = 1)
             else geom_text(data = l, aes(label = gene), size = 3, color = "black", vjust = -0.8)
  }
  ggsave(paste0(out, "_", p, ".png"), g, width = 12, height = 4, dpi = 300)
  g
}
gs <- lapply(intersect(c("STM", "PTM"), unique(d$population)), mkp)
png(paste0(out, "_AB.png"), width = 12, height = 4 * length(gs), units = "in", res = 300)
grid::grid.newpage(); grid::pushViewport(grid::viewport(layout = grid::grid.layout(length(gs), 1)))
for (i in seq_along(gs)) print(gs[[i]] + labs(tag = LETTERS[i]), vp = grid::viewport(layout.pos.row = i, layout.pos.col = 1))
dev.off()
cat("selesai:", out, "\n")
