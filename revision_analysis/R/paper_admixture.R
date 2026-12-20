# ADMIXTURE gaya paper (diadaptasi dari admixture_plot.r [GitHub] dan visualization.r milik penulis)
# - plot batang base R, satu panel per K, label "K = x / CV = y" di kanan
# - sampel diurut menurut Bangsa lalu Breed; garis pemisah & label per Breed
#   (perbaikan: di visualization.r lama, batas Breed diambil dari table() yang urut abjad, bukan urutan plot)
# Argumen: fam meta_csv|NA sample_info q_template(berisi {K}) cv_file Klist(2,3,4) out_png [palette: paper|rainbow]
args <- commandArgs(TRUE)
fam_f <- args[1]; meta_path <- args[2]; sinfo_path <- args[3]; qtpl <- args[4]; cv_f <- args[5]
Klist <- as.numeric(strsplit(args[6], ",")[[1]]); out <- args[7]; pal <- ifelse(length(args) >= 8, args[8], "paper")

fam <- read.table(fam_f, stringsAsFactors = FALSE)[, 1:2]; colnames(fam) <- c("FID", "ID")
if (meta_path != "NA" && file.exists(meta_path)) {
  meta <- read.csv(meta_path, stringsAsFactors = FALSE, check.names = FALSE, fileEncoding = "UTF-8-BOM"); names(meta) <- trimws(names(meta))
  meta <- meta[, c("ID", "Breed", "Bangsa")]
} else {
  si <- read.delim(sinfo_path, stringsAsFactors = FALSE)
  br <- c(STM = "Sonok-Type", PTM = "Production-Type", Bos_javanicus = "Javan Banteng", Bos_indicus = "Bos indicus")
  bg <- c(STM = "Madura", PTM = "Madura", Bos_javanicus = "Bos javanicus", Bos_indicus = "Bos indicus")
  meta <- data.frame(ID = si$ID, Breed = unname(br[si$group]), Bangsa = unname(bg[si$group]))
}
meta$ID <- trimws(meta$ID); meta <- meta[!duplicated(meta$ID), ]
d <- merge(data.frame(ID = fam$ID, row = seq_len(nrow(fam))), meta, by = "ID", all.x = TRUE)
d$Breed[is.na(d$Breed)] <- "Unknown"; d$Bangsa[is.na(d$Bangsa)] <- "Unknown"
d <- d[order(d$Bangsa, d$Breed, d$ID), ]

r <- rle(d$Breed); pop_breaks <- cumsum(r$lengths); pop_centers <- pop_breaks - r$lengths / 2

# CV: format "CV error (K=2): 0.5" (keluaran admixture) atau tabel K<TAB>CV
cvl <- readLines(cv_f)
if (any(grepl("CV error", cvl))) {
  cvl <- cvl[grepl("CV error", cvl)]
  cv <- data.frame(K = as.numeric(sub(".*K=([0-9]+).*", "\\1", cvl)), CV = as.numeric(sub(".*: *", "", cvl)))
} else { cv <- read.delim(cv_f); cv <- data.frame(K = cv[[1]], CV = cv[[2]]) }

cols_for <- function(K) if (pal == "rainbow") rainbow(K) else rep(c("cyan", "red", "gold", "blue", "green", "purple", "orange", "brown"), length.out = K)
draw <- function() {
  par(mfrow = c(length(Klist), 1), mar = c(1, 4, 1, 6), oma = c(4, 0, 0, 0))
  for (K in Klist) {
    Q <- as.matrix(read.table(gsub("{K}", K, qtpl, fixed = TRUE)))
    Q <- Q[d$row, , drop = FALSE]
    barplot(t(Q), border = NA, space = 0, col = cols_for(K), axes = FALSE)
    axis(2, las = 1); abline(v = pop_breaks, lwd = 1.5)
    cvv <- cv$CV[cv$K == K]
    mtext(paste0("K = ", K, "\nCV = ", if (length(cvv)) round(cvv[1], 4) else "NA"), side = 4, line = 2, las = 0, cex = 0.9)
  }
  # mtext (bukan axis) agar label kelompok kecil (mis. Tharparkar, n = 1) tidak dibuang karena tumpang tindih;
  # kelompok sempit diturunkan satu baris
  # baris label dipilih otomatis: label yang bertumpuk dengan label sebelumnya pindah ke baris berikutnya
  w <- strwidth(r$values, cex = 0.6 / par("cex")) * 1.1; last <- numeric(0); ln <- integer(length(r$values))
  for (i in seq_along(r$values)) {
    j <- 1; while (j <= length(last) && pop_centers[i] - w[i] / 2 < last[j]) j <- j + 1
    last[j] <- pop_centers[i] + w[i] / 2; ln[i] <- j
  }
  mtext(r$values, side = 1, at = pop_centers, line = 1 + (ln - 1) * 1.1, cex = 0.6)
}
png(out, width = 10, height = 2 + 1.4 * length(Klist), units = "in", res = 600); draw(); dev.off()
pdf(sub("\\.png$", ".pdf", out), width = 10, height = 2 + 1.4 * length(Klist)); draw(); dev.off()
write.table(d[, c("ID", "Bangsa", "Breed")], sub("\\.png$", "_sample_order.tsv", out), sep = "\t", quote = FALSE, row.names = FALSE)
cat("selesai:", out, "\n")
