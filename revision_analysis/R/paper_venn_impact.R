# Venn persentase SNP spesifik + pie dampak VEP (gaya paper; diadaptasi dari vendiagram_plot.r milik penulis)
# Perbaikan dari skrip lama: (1) label kelompok mengikuti isi file (lama: 0000 dianggap Madura padahal = Pelaihari),
# (2) persen di legenda tidak lagi dikali 100 dua kali.
# Argumen: venn_counts.tsv impact_STM.tsv|NA impact_PTM.tsv|NA impact_shared.tsv|NA out_png
args <- commandArgs(TRUE)
cf <- args[1]; fS <- args[2]; fP <- args[3]; fB <- args[4]; out <- args[5]
suppressPackageStartupMessages(library(ggplot2))
cn <- read.delim(cf, stringsAsFactors = FALSE)
g <- function(k) as.numeric(cn[[2]][cn[[1]] == k][1])
nS <- g("STM_only"); nP <- g("PTM_only"); nB <- g("shared"); tot <- nS + nP + nB

circ <- function(x0, r = 2, n = 200) { t <- seq(0, 2 * pi, length.out = n); data.frame(x = x0 + r * cos(t), y = r * sin(t)) }
cd <- rbind(cbind(circ(-1), group = "STM"), cbind(circ(1), group = "PTM"))
venn <- ggplot(cd, aes(x, y, group = group, fill = group)) + geom_polygon(alpha = 0.4, colour = "black") +
  annotate("text", x = -1.5, y = 0, label = sprintf("%.2f%%\n(%s)", 100 * nS / tot, format(nS, big.mark = ",")), size = 6) +
  annotate("text", x = 0, y = 0, label = sprintf("%.2f%%\n(%s)", 100 * nB / tot, format(nB, big.mark = ",")), size = 6) +
  annotate("text", x = 1.5, y = 0, label = sprintf("%.2f%%\n(%s)", 100 * nP / tot, format(nP, big.mark = ",")), size = 6) +
  annotate("text", x = -1, y = 2.4, label = "STM", size = 8, fontface = "bold") +
  annotate("text", x = 1, y = 2.4, label = "PTM", size = 8, fontface = "bold") +
  scale_fill_manual(values = c(STM = "lightgreen", PTM = "lightpink")) + coord_fixed() + theme_void() + theme(legend.position = "none")

pie <- function(f, title) {
  if (is.na(f) || f == "NA" || !file.exists(f)) return(NULL)
  x <- read.delim(f, stringsAsFactors = FALSE); names(x) <- c("IMPACT", "COUNT")
  x$Percentage <- x$COUNT / sum(x$COUNT) * 100            # % dari semua SNP (termasuk MODIFIER), tanpa normalisasi ulang
  x <- x[x$IMPACT %in% c("HIGH", "MODERATE", "LOW"), ]
  x$IMPACT <- factor(x$IMPACT, levels = c("HIGH", "MODERATE", "LOW")); x <- x[order(x$IMPACT), ]
  labs_ <- setNames(sprintf("%s (%.3f%%)", x$IMPACT, x$Percentage), as.character(x$IMPACT))
  ggplot(x, aes(x = "", y = Percentage, fill = IMPACT)) + geom_bar(stat = "identity", width = 1, colour = "white", linewidth = 0.4) +
    coord_polar("y") + labs(title = title, fill = "Impact (% of all SNPs)") +
    scale_fill_manual(breaks = c("HIGH", "MODERATE", "LOW"), values = c(HIGH = "#E64B35", MODERATE = "#4DBBD5", LOW = "#00A087"), labels = labs_) +
    theme_void() + theme(plot.title = element_text(size = 14, face = "bold", hjust = 0.5))
}
pies <- Filter(Negate(is.null), list(pie(fS, "STM-specific SNP impact"), pie(fB, "Shared SNP impact"), pie(fP, "PTM-specific SNP impact")))

png(out, width = 16, height = 10, units = "in", res = 600)
grid::grid.newpage(); np <- max(1, length(pies))
grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, np, heights = grid::unit(c(1.1, 1), "null"))))
print(venn + labs(tag = "A)"), vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1:np))
for (i in seq_along(pies)) print(pies[[i]] + labs(tag = paste0(LETTERS[i + 1], ")")), vp = grid::viewport(layout.pos.row = 2, layout.pos.col = i))
dev.off()
cat("selesai:", out, "\n")
