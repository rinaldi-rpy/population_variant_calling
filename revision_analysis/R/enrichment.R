# Enrichment GO & KEGG dengan background eksplisit dan koreksi Benjamini-Hochberg
# Argumen: background_ensembl.txt outdir NAME=genes.txt [NAME=genes.txt ...]
args <- commandArgs(TRUE); bgf <- args[1]; D <- args[2]; sets <- args[-(1:2)]
for (p in c("clusterProfiler", "org.Bt.eg.db")) if (!requireNamespace(p, quietly = TRUE))
  stop("Paket ", p, " belum terpasang: BiocManager::install('", p, "')")
suppressPackageStartupMessages({ library(clusterProfiler); library(org.Bt.eg.db) })

bg <- unique(readLines(bgf)); bg <- bg[nzchar(bg)]
bg_ez <- suppressWarnings(bitr(bg, "ENSEMBL", "ENTREZID", OrgDb = org.Bt.eg.db))
MIN_GS <- 5; MAX_GS <- 500
all <- list(); sizes <- list()
for (s in sets) {
  nm <- sub("=.*", "", s); g <- unique(readLines(sub("^[^=]*=", "", s))); g <- g[nzchar(g)]
  ez <- suppressWarnings(bitr(g, "ENSEMBL", "ENTREZID", OrgDb = org.Bt.eg.db))
  sizes[[nm]] <- data.frame(gene_set = nm, n_input = length(g), n_mapped_entrez = length(unique(ez$ENSEMBL)),
                            background_n = length(bg), background_mapped_entrez = length(unique(bg_ez$ENSEMBL)))
  if (length(g) < 3) next
  go <- tryCatch(enrichGO(g, OrgDb = org.Bt.eg.db, keyType = "ENSEMBL", ont = "ALL", universe = bg,
                          pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = MIN_GS,
                          maxGSSize = MAX_GS, readable = TRUE), error = function(e) NULL)
  if (!is.null(go) && nrow(as.data.frame(go))) { x <- as.data.frame(go); x$database <- paste0("GO_", x$ONTOLOGY); x$ONTOLOGY <- NULL
    x$gene_set <- nm; all[[paste(nm, "GO")]] <- x }
  kg <- tryCatch(enrichKEGG(unique(ez$ENTREZID), organism = "bta", keyType = "kegg", universe = unique(bg_ez$ENTREZID),
                            pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = MIN_GS, maxGSSize = MAX_GS),
                 error = function(e) { message("KEGG gagal (perlu internet): ", conditionMessage(e)); NULL })
  if (!is.null(kg) && nrow(as.data.frame(kg))) { kg <- setReadable(kg, OrgDb = org.Bt.eg.db, keyType = "ENTREZID")
    x <- as.data.frame(kg); x$database <- "KEGG"; x$gene_set <- nm; all[[paste(nm, "KEGG")]] <- x }
}
write.table(do.call(rbind, sizes), file.path(D, "enrichment_gene_set_sizes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cols <- c("gene_set", "database", "ID", "Description", "GeneRatio", "BgRatio", "Count", "pvalue", "p.adjust", "qvalue", "geneID")
res <- do.call(rbind, lapply(all, function(x) x[, intersect(cols, names(x))]))
if (is.null(res) || !nrow(res)) { cat("tidak ada hasil enrichment\n"); quit(save = "no") }
res <- res[order(res$gene_set, res$p.adjust, res$pvalue), ]
res$evidence <- ifelse(res$p.adjust < 0.05, "FDR<0.05", ifelse(res$pvalue < 0.05, "nominal_only_exploratory", "ns"))
res$weak_le2_genes <- res$Count <= 2
write.table(res, file.path(D, "enrichment_all_terms.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(res[res$p.adjust < 0.05, ], file.path(D, "enrichment_significant_FDR05.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(res[res$pvalue < 0.05, ], file.path(D, "enrichment_nominal_p05.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(table(res$gene_set, res$evidence))

if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  for (nm in unique(res$gene_set)) {
    x <- res[res$gene_set == nm & res$pvalue < 0.05, ]; if (!nrow(x)) next
    x <- head(x[order(x$pvalue), ], 25)
    x$rich <- sapply(strsplit(x$GeneRatio, "/"), function(v) as.numeric(v[1]) / as.numeric(v[2]))
    x$Description <- factor(x$Description, levels = rev(unique(x$Description)))
    p <- ggplot(x, aes(rich, Description, size = Count, colour = p.adjust)) + geom_point() +
      facet_grid(database ~ ., scales = "free_y", space = "free_y") +
      scale_colour_gradient(low = "#b30000", high = "#9ecae1", name = "FDR (BH)") +
      labs(x = "Gene ratio", y = NULL, size = "Genes", title = paste("Enrichment:", nm),
           caption = "terms with nominal P<0.05 shown; colour = BH-adjusted P") + theme_bw(base_size = 9)
    ggsave(file.path(D, paste0("enrichment_dotplot_", nm, ".png")), p, width = 8, height = 2 + .22 * nrow(x), dpi = 300)
  }
}
