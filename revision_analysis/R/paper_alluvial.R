# Diagram alluvial tiga kolom gaya paper (diadaptasi dari Untitled-1.r milik penulis):
# Kelompok (STM/PTM) -> term GO/KEGG -> gen, memakai hasil enrichment revisi (BH-FDR), bukan DAVID tanpa koreksi.
# Argumen: enrichment_all_terms.tsv out_prefix [fdr=0.05] [max_terms_per_panel=15]
args <- commandArgs(TRUE)
f <- args[1]; out <- args[2]
fdr <- ifelse(length(args) >= 3, as.numeric(args[3]), 0.05)
mx  <- ifelse(length(args) >= 4, as.numeric(args[4]), 15)
for (p in c("ggplot2", "ggalluvial")) if (!requireNamespace(p, quietly = TRUE)) stop("paket ", p, " belum terpasang")
suppressPackageStartupMessages({ library(ggplot2); library(ggalluvial) })

e <- read.delim(f, stringsAsFactors = FALSE)
e <- e[e$gene_set %in% c("STM", "PTM"), ]
sel <- e[e$p.adjust < fdr, ]; basis <- sprintf("FDR (BH) < %.2f", fdr)
if (!nrow(sel)) { sel <- e[e$pvalue < 0.05, ]; basis <- "nominal P < 0.05 (exploratory; no term passed FDR)" }
if (!nrow(sel)) { cat("tidak ada term untuk digambar\n"); quit(save = "no") }

panel <- function(db_rx, lab_term, title, file) {
  x <- sel[grepl(db_rx, sel$database), ]
  if (!nrow(x)) return(invisible())
  x <- x[order(x$p.adjust), ]
  keep <- unique(unlist(lapply(split(x, x$gene_set), function(d) head(d$Description, mx))))
  x <- x[x$Description %in% keep, ]
  long <- do.call(rbind, lapply(seq_len(nrow(x)), function(i)
    data.frame(population = x$gene_set[i], term = x$Description[i], gene = strsplit(x$geneID[i], "/")[[1]], freq = 1)))
  long <- unique(long)
  write.table(long, paste0(out, "_", file, ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  p <- ggplot(long, aes(axis1 = population, axis2 = term, axis3 = gene, y = freq)) +
    geom_alluvium(aes(fill = population), alpha = 0.7) +
    geom_stratum(width = 0.25, fill = "grey90", color = "black") +
    geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3) +
    scale_x_discrete(limits = c("Population", lab_term, "Gene"), expand = c(0.1, 0.05)) +
    theme_minimal() +
    labs(y = "Gene count", title = title, caption = paste("Terms selected by", basis))
  h <- max(8, 0.18 * length(unique(long$gene)))
  ggsave(paste0(out, "_", file, ".png"), p, width = 32, height = h, dpi = 600, limitsize = FALSE)
}
panel("^GO_", "GO term", "A. Population - GO terms - Genes", "A_GO")
panel("^KEGG$", "KEGG pathway", "B. Population - KEGG pathways - Genes", "B_KEGG")
cat("selesai:", out, "|", basis, "\n")
