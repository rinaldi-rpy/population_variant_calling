# PCA (hanya tabel): % varians yang benar (eigenvalue / trace GRM) dan uji seberapa besar PC
# dijelaskan oleh batch vs kelompok.
# Argumen: eigenvec eigenval trace sample_info out_prefix
args <- commandArgs(TRUE)
ev  <- read.table(args[1], header = FALSE, stringsAsFactors = FALSE)
val <- scan(args[2], quiet = TRUE)
tr  <- scan(args[3], quiet = TRUE)
si  <- read.delim(args[4], stringsAsFactors = FALSE)
out <- args[5]

colnames(ev) <- c("FID", "IID", paste0("PC", seq_len(ncol(ev) - 2)))
pct <- 100 * val / tr
write.table(data.frame(PC = paste0("PC", seq_along(val)), eigenvalue = val,
                       pct_variance_of_total = round(pct, 2),
                       pct_of_top10_only_OLD_METHOD = round(100 * val / sum(val), 2)),
            paste0(out, "_variance.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

d <- merge(ev, si, by.x = "IID", by.y = "ID", all.x = TRUE)
d$group[is.na(d$group)] <- "unknown"

# Uji: R2 PC ~ batch dan PC ~ group
res <- do.call(rbind, lapply(paste0("PC", 1:min(4, length(val))), function(pc) {
  r2 <- function(f) { if (length(unique(d[[f]])) < 2) return(NA); summary(lm(d[[pc]] ~ factor(d[[f]])))$r.squared }
  data.frame(PC = pc, R2_group = round(r2("group"), 3), R2_batch = round(r2("batch"), 3),
             R2_source = round(r2("source"), 3), R2_sex = round(r2("sex"), 3))
}))
# di dalam Madura saja: apakah batch menjelaskan PC setelah kelompok diperhitungkan?
m <- d[d$group %in% c("STM", "PTM"), ]
if (nrow(m) > 3 && length(unique(m$batch)) > 1) {
  res$p_batch_within_Madura_adj_group <- sapply(res$PC, function(pc)
    signif(anova(lm(m[[pc]] ~ factor(m$group)), lm(m[[pc]] ~ factor(m$group) + factor(m$batch)))$`Pr(>F)`[2], 3))
}
write.table(res, paste0(out, "_batch_test.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Gambar PCA dibuat oleh R/original/pca_plot.r (script repo, tidak diubah); file ini hanya membuat tabel.
cat("selesai", out, "\n")
