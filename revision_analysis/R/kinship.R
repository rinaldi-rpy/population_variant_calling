# Kekerabatan antar 21 sapi Madura: klasifikasi pasangan, ringkasan, heatmap, dan daftar hewan tidak berkerabat
# (kerabat derajat-1 dibuang dengan algoritma greedy).
# Argumen: type(king|genome) file sample_info outdir stm_list ptm_list
args <- commandArgs(TRUE)
type <- args[1]; f <- args[2]; si <- read.delim(args[3], stringsAsFactors = FALSE); D <- args[4]
stm <- readLines(args[5]); ptm <- readLines(args[6])
stm <- stm[nzchar(stm)]; ptm <- ptm[nzchar(ptm)]

if (type == "king") {
  k <- read.table(f, header = TRUE, comment.char = "", stringsAsFactors = FALSE)
  pr <- data.frame(ID1 = k[[2]], ID2 = k[[4]], kinship = k[[ncol(k)]], IBS0 = k$IBS0)
} else {
  k <- read.table(f, header = TRUE, stringsAsFactors = FALSE)
  pr <- data.frame(ID1 = k$IID1, ID2 = k$IID2, kinship = k$PI_HAT / 2, IBS0 = k$Z0)
}
cls <- function(x) ifelse(x > 0.354, "duplicate_or_MZ", ifelse(x > 0.177, "first_degree",
                   ifelse(x > 0.0884, "second_degree", ifelse(x > 0.0442, "third_degree", "unrelated"))))
grp <- function(id) ifelse(id %in% stm, "STM", ifelse(id %in% ptm, "PTM", "other"))
pr$group1 <- grp(pr$ID1); pr$group2 <- grp(pr$ID2)
pr$comparison <- ifelse(pr$group1 == pr$group2, paste0("within_", pr$group1), "between")
pr$relation <- cls(pr$kinship)
pr <- pr[order(-pr$kinship), ]
write.table(pr[, c("ID1", "group1", "ID2", "group2", "comparison", "kinship", "IBS0", "relation")],
            file.path(D, "all_pairs_kinship.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
rel <- pr[pr$kinship > 0.0442, c("ID1", "group1", "ID2", "group2", "kinship", "relation")]
write.table(rel, file.path(D, "related_pairs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ringkasan per perbandingan
sm <- do.call(rbind, lapply(split(pr, pr$comparison), function(x) data.frame(
  comparison = x$comparison[1], n_pairs = nrow(x), mean_kinship = round(mean(x$kinship), 4),
  sd_kinship = round(sd(x$kinship), 4), max_kinship = round(max(x$kinship), 4),
  n_first_degree_or_closer = sum(x$kinship > 0.177), n_second_degree = sum(x$kinship > 0.0884 & x$kinship <= 0.177),
  n_third_degree = sum(x$kinship > 0.0442 & x$kinship <= 0.0884))))
w <- pr[pr$comparison %in% c("within_STM", "within_PTM"), ]
if (length(unique(w$comparison)) == 2)
  sm$p_wilcox_within_STM_vs_PTM <- signif(wilcox.test(kinship ~ comparison, data = w)$p.value, 3)

# greedy: buang hewan dengan pasangan derajat-1 terbanyak; seri -> dari populasi terbesar
keep <- c(stm, ptm); removed <- character(0)
repeat {
  x <- pr[pr$kinship > 0.177 & pr$ID1 %in% keep & pr$ID2 %in% keep, ]
  if (nrow(x) == 0) break
  cnt <- table(c(x$ID1, x$ID2))
  cand <- names(cnt)[cnt == max(cnt)]
  nS <- sum(keep %in% stm); nP <- sum(keep %in% ptm)
  pref <- if (nS >= nP) cand[cand %in% stm] else cand[cand %in% ptm]
  drop <- sort(if (length(pref)) pref else cand)[1]
  keep <- setdiff(keep, drop); removed <- c(removed, drop)
}
writeLines(keep[keep %in% stm], file.path(D, "unrelated_STM.txt"))
writeLines(keep[keep %in% ptm], file.path(D, "unrelated_PTM.txt"))
writeLines(keep, file.path(D, "unrelated_all.txt"))
writeLines(removed, file.path(D, "removed_first_degree.txt"))
sm$removed_for_unrelated_set <- if (length(removed)) paste(removed, collapse = ",") else "none"
write.table(sm, file.path(D, "kinship_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  ids <- c(stm, ptm)
  M <- rbind(pr[, c("ID1", "ID2", "kinship")], setNames(pr[, c("ID2", "ID1", "kinship")], c("ID1", "ID2", "kinship")))
  short_id <- function(x) sub("_FKDN[0-9].*$", "", x)  # HL98_FKDN250108268-1A_22M7YGLT4 -> HL98 (label gambar)
  M$ID1 <- factor(short_id(M$ID1), levels = short_id(ids)); M$ID2 <- factor(short_id(M$ID2), levels = short_id(ids))
  p <- ggplot(M, aes(ID1, ID2, fill = kinship)) + geom_tile() +
    scale_fill_gradient2(low = "white", mid = "#fdd49e", high = "#b30000", midpoint = 0.1) +
    geom_vline(xintercept = length(stm) + .5) + geom_hline(yintercept = length(stm) + .5) +
    labs(x = NULL, y = NULL, fill = "KING kinship", title = "Pairwise kinship (STM | PTM)") +
    theme_minimal(base_size = 9) + theme(axis.text.x = element_text(angle = 90))
  ggsave(file.path(D, "kinship_heatmap.png"), p, width = 7, height = 6, dpi = 300)
  ggsave(file.path(D, "kinship_heatmap.pdf"), p, width = 7, height = 6)
}
cat("selesai\n")
