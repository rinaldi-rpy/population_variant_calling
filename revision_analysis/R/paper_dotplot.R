# Dot plot enrichment gaya paper (diadaptasi dari dot_plot_pathway.r milik penulis, versi Benjamini)
# - Panel A: KEGG; Panel B: GO dengan facet BP/CC/MF
# - x = Rich factor (Count / jumlah gen term di background = "Pop Hits" DAVID), ukuran = jumlah gen,
#   warna = P Benjamini (BH) dengan palet merah-kuning-hijau-cyan-biru (terbalik) seperti skrip asli
# - term yang digambar: P nominal < pmax, maks. topn per KEGG dan per ontologi GO (urut P)
# Argumen: enrichment_all_terms.tsv out_prefix pmax topn [gene_set ...]
args <- commandArgs(TRUE)
f <- args[1]; out <- args[2]; pmax <- as.numeric(args[3]); topn <- as.numeric(args[4])
sets <- if (length(args) > 4) args[5:length(args)] else NULL
suppressPackageStartupMessages(library(ggplot2))
has_pw <- requireNamespace("patchwork", quietly = TRUE)

x <- read.delim(f, stringsAsFactors = FALSE, quote = "")
x$PopHits <- as.numeric(sub("/.*", "", x$BgRatio))
x$Count <- as.numeric(x$Count); x$pvalue <- as.numeric(x$pvalue); x$Benjamini <- as.numeric(x$p.adjust)
x$RichFactor <- x$Count / x$PopHits
x <- x[is.finite(x$RichFactor) & x$PopHits > 0 & is.finite(x$pvalue) & x$pvalue < pmax, ]
if (is.null(sets)) sets <- unique(x$gene_set)
title_of <- c(STM = "STM", PTM = "PTM", allTopFST = "Top F_ST regions", ROHisland_STM = "ROH islands STM", ROHisland_PTM = "ROH islands PTM")

pick <- function(d) do.call(rbind, lapply(split(d, d$database), function(z) head(z[order(z$pvalue), ], topn)))
col_scale <- scale_color_gradientn(colours = c("red", "yellow", "green", "cyan", "blue"), trans = "reverse", limits = c(1, 0))  # skala 0-1 sama di semua panel agar warna sebanding
th <- theme_bw() + theme(axis.title.x = element_text(face = "bold"), axis.text.x = element_text(face = "bold"),
                         axis.text.y = element_text(face = "bold"))
empty <- function(t) ggplot() + annotate("text", x = 0, y = 0, label = sprintf("No term with P < %g", pmax)) +
  labs(title = t) + theme_void()
wrap <- function(s) vapply(s, function(z) paste(strwrap(z, 55), collapse = "\n"), "")

panels <- function(s) {
  d <- x[x$gene_set == s, ]; lab <- if (!is.na(title_of[s])) title_of[s] else s
  k <- d[d$database == "KEGG", ]; g <- d[grepl("^GO_", d$database), ]
  pA <- if (nrow(k)) {
    k <- pick(k); k$Term <- wrap(k$Description)
    ggplot(k, aes(RichFactor, reorder(Term, RichFactor))) + geom_point(aes(size = Count, color = Benjamini)) +
      labs(title = paste0("Statistics of Pathway Enrichment (", lab, ")"), x = "Rich factor", y = NULL,
           size = "Gene number", color = "Benjamini P-value") + col_scale +
      guides(color = guide_colorbar(order = 1), size = guide_legend(order = 2)) + th
  } else empty(paste0("Statistics of Pathway Enrichment (", lab, ")"))
  pB <- if (nrow(g)) {
    g <- pick(g); g$Term <- wrap(g$Description); g$Ontology <- sub("^GO_", "", g$database)
    ggplot(g, aes(RichFactor, reorder(Term, RichFactor))) + geom_point(aes(size = Count, color = Benjamini)) +
      labs(title = paste0("Statistics of GO Enrichment (", lab, ")"), x = "Rich factor", y = NULL,
           size = "Gene number", color = "Benjamini P-value") + col_scale +
      guides(color = guide_colorbar(order = 1), size = guide_legend(order = 2)) +
      facet_grid(Ontology ~ ., scales = "free_y", space = "free_y") + th +
      theme(strip.background = element_rect(fill = "grey90", colour = "grey60"), strip.text = element_text(face = "bold"))
  } else empty(paste0("Statistics of GO Enrichment (", lab, ")"))
  nG <- if (nrow(g)) nrow(pick(g)) else 1; nK <- if (nrow(k)) nrow(pick(k)) else 1
  list(A = pA, B = pB, h = max(4, 0.28 * max(nK, nG) + 1.5))
}

save_rows <- function(pl, file, tags) {
  h <- sum(vapply(pl, function(p) p$h, 0))
  if (has_pw) {
    library(patchwork)
    w <- Reduce(`/`, lapply(pl, function(p) (p$A | p$B) + plot_layout(widths = c(1, 1.2))))
    w <- w + plot_layout(heights = vapply(pl, function(p) p$h, 0)) + plot_annotation(tag_levels = list(tags))
    ggsave(file, w, width = 16, height = h, dpi = 600, limitsize = FALSE)
  } else {
    png(file, width = 16, height = h, units = "in", res = 600); grid::grid.newpage()
    hs <- vapply(pl, function(p) p$h, 0)
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(length(pl), 2, heights = grid::unit(hs, "null"), widths = grid::unit(c(1, 1.2), "null"))))
    i <- 0
    for (r in seq_along(pl)) for (cc in 1:2) { i <- i + 1
      print(pl[[r]][[cc]] + labs(tag = tags[i]), vp = grid::viewport(layout.pos.row = r, layout.pos.col = cc)) }
    dev.off()
  }
}

done <- character(0)
for (s in sets) {
  save_rows(list(panels(s)), paste0(out, "_", s, ".png"), c("A", "B")); done <- c(done, s)
}
# gabungan STM + PTM (seperti combined.png di skrip asli)
if (all(c("STM", "PTM") %in% sets)) save_rows(list(panels("STM"), panels("PTM")), paste0(out, "_STM_PTM.png"), c("A", "B", "C", "D"))
if (all(c("ROHisland_STM", "ROHisland_PTM") %in% sets))
  save_rows(list(panels("ROHisland_STM"), panels("ROHisland_PTM")), paste0(out, "_ROHisland_STM_PTM.png"), c("A", "B", "C", "D"))
# tabel term yang digambar
tab <- do.call(rbind, lapply(sets, function(s) { d <- x[x$gene_set == s, ]; if (nrow(d)) pick(d) }))
if (!is.null(tab)) write.table(tab[, c("gene_set", "database", "ID", "Description", "Count", "PopHits", "RichFactor", "pvalue", "Benjamini", "geneID")],
                               paste0(out, "_terms_plotted.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("selesai:", paste(done, collapse = ", "), "\n")
