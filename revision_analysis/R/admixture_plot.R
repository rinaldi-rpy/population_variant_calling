# ADMIXTURE (hanya tabel): Q replikasi terbaik per K + konsistensi antar replikasi
# Argumen: admixture_dir data.fam sample_info
args <- commandArgs(TRUE)
A <- args[1]
fam <- read.table(args[2], stringsAsFactors = FALSE)[, 2]
si  <- read.delim(args[3], stringsAsFactors = FALSE)
cvs <- read.delim(file.path(A, "cv_summary.tsv"))
cvr <- read.delim(file.path(A, "cv_loglik.tsv"))
grp <- si$group[match(fam, si$ID)]; grp[is.na(grp)] <- "unknown"
ord_g <- c("Bos_javanicus", "Bos_indicus", "STM", "PTM", "unknown")

long <- do.call(rbind, lapply(seq_len(nrow(cvs)), function(i) {
  K <- cvs$K[i]; r <- cvs$best_rep[i]
  q <- read.table(file.path(A, sprintf("K%d_r%d", K, r), sprintf("data.%d.Q", K)))
  write.table(cbind(ID = fam, group = grp, round(q, 4)), file.path(A, sprintf("best_K%d.Q.tsv", K)),
              sep = "\t", quote = FALSE, row.names = FALSE)
  o <- order(factor(grp, levels = ord_g), -q[, which.max(colMeans(q))])
  data.frame(ID = factor(fam[o], levels = fam[o]), group = grp[o], K = paste0("K=", K, "  CV=", sprintf("%.4f", cvs$CV_mean[i])),
             comp = rep(paste0("C", 1:K), each = length(o)), q = unlist(q[o, ]))
}))

# Konsistensi antar replikasi (pengganti CLUMPP): sejajarkan kolom tiap replikasi ke replikasi terbaik
# dengan permutasi yang meminimalkan selisih, lalu hitung kemiripan = 1 - rata-rata |selisih|.
perms <- function(v) if (length(v) <= 1) list(v) else do.call(c, lapply(seq_along(v), function(i) lapply(perms(v[-i]), function(p) c(v[i], p))))
cons <- do.call(rbind, lapply(seq_len(nrow(cvs)), function(i) {
  K <- cvs$K[i]; best <- as.matrix(read.table(file.path(A, sprintf("K%d_r%d", K, cvs$best_rep[i]), sprintf("data.%d.Q", K))))
  reps <- cvr$rep[cvr$K == K]; P <- perms(seq_len(K))
  sim <- sapply(reps, function(r) {
    f <- file.path(A, sprintf("K%d_r%d", K, r), sprintf("data.%d.Q", K)); if (!file.exists(f)) return(NA)
    q <- as.matrix(read.table(f)); 1 - min(sapply(P, function(p) mean(abs(q[, p] - best))))
  })
  data.frame(K = K, n_reps = length(reps), mean_similarity_to_best = round(mean(sim, na.rm = TRUE), 4),
             min_similarity = round(min(sim, na.rm = TRUE), 4), n_reps_similarity_ge_0.99 = sum(sim >= 0.99, na.rm = TRUE),
             loglik_sd = round(sd(cvr$loglik[cvr$K == K]), 2))
}))
write.table(cons, file.path(A, "replicate_consistency.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(cons)

# FigS11: CV error per K (titik = replikasi, garis = rata-rata)
png(file.path(A, "admixture_cv.png"), width = 5, height = 4, units = "in", res = 300)
plot(cvr$K, cvr$CV, pch = 16, col = "grey60", xaxt = "n", xlab = "K", ylab = "Cross-validation error",
     main = sprintf("ADMIXTURE CV error (%d replicates per K)", max(table(cvr$K))))
axis(1, at = cvs$K); lines(cvs$K, cvs$CV_mean, type = "b", pch = 19, lwd = 2)
dev.off()

# Gambar ADMIXTURE dibuat oleh R/original/admixture_plot.r (script repo, tidak diubah).
cat("selesai\n")
