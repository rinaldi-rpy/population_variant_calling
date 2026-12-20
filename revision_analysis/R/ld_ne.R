# LD decay dan estimasi Ne historis dari r2 (Sved 1971; koreksi ukuran sampel E[r2] = 1/(1+4Nc) + 1/n)
# Ne(t) = (1/(r2 - 1/n) - 1) / (4c),  t = 1/(2c) generasi lalu,  c = Morgan (jarak Mb x cM/Mb / 100)
# CATATAN: dengan n = 9-12 hewan, estimasi ini kasar dan hanya indikatif (sebutkan di naskah).
# Argumen: dir nSTM nPTM cM_per_Mb
args <- commandArgs(TRUE); D <- args[1]; nS <- as.numeric(args[2]); nP <- as.numeric(args[3]); cmmb <- as.numeric(args[4])
rd <- function(f) if (requireNamespace("data.table", quietly = TRUE)) as.data.frame(data.table::fread(cmd = paste("gzip -dc", shQuote(f)))) else read.table(gzfile(f), header = TRUE)  # tanpa R.utils
bins <- c(0, 10, 25, 50, 100, 200, 300, 500, 750, 1000, 1500, 2000) * 1000

res <- list(); dec <- list()
for (P in c("STM", "PTM")) {
  n <- if (P == "STM") nS else nP
  x <- rd(file.path(D, sprintf("ld_%s.ld.gz", P)))
  x <- x[x$CHR_A == x$CHR_B, ]
  x$d <- abs(x$BP_B - x$BP_A)
  x$bin <- cut(x$d, bins, include.lowest = TRUE)
  a <- aggregate(cbind(R2, d) ~ bin, data = x, FUN = mean)
  a$n_pairs <- as.vector(table(x$bin)[as.character(a$bin)])
  a$group <- P; a$n_animals <- n
  a$r2_adj <- a$R2 - 1 / n
  a$c_Morgan <- a$d / 1e6 * cmmb / 100
  a$generations_ago <- 1 / (2 * a$c_Morgan)
  a$Ne <- ifelse(a$r2_adj > 0, (1 / a$r2_adj - 1) / (4 * a$c_Morgan), NA)
  res[[P]] <- a
  # LD decay halus: rata-rata r2 per 5 kb
  x$b5 <- floor(x$d / 5000) * 5 + 2.5
  dec[[P]] <- data.frame(group = P, aggregate(R2 ~ b5, data = x, FUN = mean))
}
out <- do.call(rbind, res)
out <- out[, c("group", "n_animals", "bin", "n_pairs", "d", "R2", "r2_adj", "c_Morgan", "generations_ago", "Ne")]
names(out)[5:6] <- c("mean_distance_bp", "mean_r2")
out[, 5:10] <- lapply(out[, 5:10], function(v) signif(v, 4))
write.table(out, file.path(D, "ne_historical.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
dd <- do.call(rbind, dec); names(dd)[2] <- "distance_kb_mid"
write.table(dd, file.path(D, "ld_decay.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(out)

if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  p <- ggplot(dd, aes(distance_kb_mid, R2, colour = group)) + geom_line() +
    labs(x = "Distance (kb)", y = expression("mean " * r^2), title = "LD decay") + theme_bw()
  ggsave(file.path(D, "ld_decay.png"), p, width = 5.5, height = 3.8, dpi = 300)
  o <- out[is.finite(out$Ne) & out$Ne > 0, ]
  p <- ggplot(o, aes(generations_ago, Ne, colour = group)) + geom_line() + geom_point() +
    scale_x_log10() + scale_y_log10() +
    labs(x = "Generations ago (log)", y = "Ne (log)", title = "Historical Ne from LD (indicative)",
         caption = sprintf("Sved (1971); r2 corrected by 1/n; %.1f cM/Mb assumed", cmmb)) + theme_bw()
  ggsave(file.path(D, "ne_historical.png"), p, width = 5.5, height = 3.8, dpi = 300)
}
