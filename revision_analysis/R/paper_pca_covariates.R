# PCA kovariat (gaya paper, theme_bw) untuk komentar reviewer soal lokasi, efek batch, run sekuensing, kedalaman, jenis kelamin.
# Panel: A Species:Breed | B sumber data | C run sekuensing (flowcell_lane dari ID) | D kedalaman rata-rata | E jenis kelamin | F lokasi sampling
# + tabel uji: R2 tiap kovariat untuk PC1-PC4 (semua sampel) dan, khusus Madura, p kovariat setelah dikoreksi kelompok STM/PTM.
# Argumen: eigenvec eigenval trace|NA meta_csv|NA sample_info depth_tsv|NA out_prefix title
args <- commandArgs(TRUE)
ev_f <- args[1]; eval_f <- args[2]; tr_f <- args[3]; meta_f <- args[4]; si_f <- args[5]; dp_f <- args[6]; out <- args[7]
ttl <- ifelse(length(args) >= 8, args[8], "")
suppressPackageStartupMessages(library(ggplot2))

ev <- read.table(ev_f, stringsAsFactors = FALSE); n_pc <- ncol(ev) - 2
colnames(ev) <- c("FID", "IID", paste0("PC", seq_len(n_pc)))
val <- scan(eval_f, quiet = TRUE)
tr <- if (tr_f != "NA" && file.exists(tr_f)) scan(tr_f, quiet = TRUE) else sum(val)
pct <- val / tr * 100

si <- read.delim(si_f, stringsAsFactors = FALSE)
d <- merge(ev, si, by.x = "IID", by.y = "ID", all.x = TRUE)
if (meta_f != "NA" && file.exists(meta_f)) {
  m <- read.csv(meta_f, stringsAsFactors = FALSE, check.names = FALSE, fileEncoding = "UTF-8-BOM")[, c("ID", "Breed", "Bangsa")]
  m$ID <- trimws(m$ID); d <- merge(d, m[!duplicated(m$ID), ], by.x = "IID", by.y = "ID", all.x = TRUE)
} else { d$Breed <- d$group; d$Bangsa <- d$group }
d$Breed[is.na(d$Breed)] <- d$group[is.na(d$Breed)]; d$Bangsa[is.na(d$Bangsa)] <- d$group[is.na(d$Bangsa)]
d$LegendGroup <- paste0(d$Bangsa, ": ", d$Breed)

grp_lab <- c(STM = "STM", PTM = "PTM", Bos_javanicus = "B. javanicus", Bos_indicus = "B. indicus")
d$Group <- factor(ifelse(is.na(grp_lab[d$group]), "Unknown", grp_lab[d$group]), levels = c(grp_lab, "Unknown"))
src_lab <- c(This_study_WGS = "This study (WGS, FreeBayes)", ENA_PRJNA1243309 = "B. javanicus (public reads/VCF)",
             Gao2026_VCF = "B. indicus (public VCF, Beagle-imputed, lifted over)")
d$Source <- ifelse(is.na(src_lab[d$source]), d$source, src_lab[d$source])
loc_lab <- c(STM = "Madura Island, East Java", PTM = "Pelaihari, South Kalimantan",
             Bos_javanicus = "External (B. javanicus)", Bos_indicus = "External (B. indicus)")
d$Location <- ifelse(is.na(loc_lab[d$group]), "Unknown", loc_lab[d$group])
# run sekuensing: token terakhir setelah '_' pada ID sampel studi ini (mis. 22M7WKLT4 = flowcell + lane)
madura <- d$group %in% c("STM", "PTM")
run <- sub(".*_([A-Za-z0-9]+)$", "\\1", d$IID)
d$SeqRun <- ifelse(madura & run != d$IID, run, "External")
if (!all(is.na(d$batch)) && any(madura & d$batch != d$source, na.rm = TRUE)) d$SeqRun[madura] <- d$batch[madura]
d$Sex <- ifelse(is.na(d$sex) | d$sex == "NA", "Unknown", ifelse(d$sex == "M", "Male", ifelse(d$sex == "F", "Female", d$sex)))
d$MeanDepth <- NA_real_
if (dp_f != "NA" && file.exists(dp_f)) {
  dp <- read.delim(dp_f, stringsAsFactors = FALSE, check.names = FALSE)
  d$MeanDepth <- as.numeric(dp$mean_DP[match(d$IID, dp$ID)])
}

shapes <- c(STM = 3, PTM = 0, "B. javanicus" = 15, "B. indicus" = 16, Unknown = 4)
lab <- function(i) sprintf("PC%d (%.2f%%)", i, pct[i])
base <- function(col, title, legend) {
  ggplot(d, aes(PC1, PC2)) +
    geom_point(aes(color = .data[[col]], shape = Group), size = 2.6, alpha = 0.9, na.rm = TRUE) +
    scale_shape_manual(values = shapes, drop = TRUE) +
    labs(x = lab(1), y = lab(2), color = legend, shape = "Group", title = title) +
    theme_bw(base_size = 9) + theme(plot.title = element_text(face = "bold"), legend.key.size = unit(0.35, "cm"))
}
pA <- base("LegendGroup", "A. Species: Breed", "Species: Breed")
pB <- base("Source", "B. Data source / pipeline", "Data source")
pC <- base("SeqRun", "C. Sequencing run (flowcell_lane)", "Run")
pD <- ggplot(d, aes(PC1, PC2)) +
  geom_point(aes(color = MeanDepth, shape = Group), size = 2.6, alpha = 0.9) +
  scale_color_gradient(low = "#fdd49e", high = "#b30000", na.value = "grey70", name = "Mean depth (x)") +
  scale_shape_manual(values = shapes) + labs(x = lab(1), y = lab(2), shape = "Group", title = "D. Mean sequencing depth (FORMAT/DP)") +
  theme_bw(base_size = 9) + theme(plot.title = element_text(face = "bold"), legend.key.size = unit(0.35, "cm"))
pE <- base("Sex", "E. Sex", "Sex")
pF <- base("Location", "F. Sampling location", "Location")
has_sex <- any(d$Sex[madura] %in% c("Male", "Female"))
pF <- pF + ggtitle(if (has_sex) "F. Sampling location" else "E. Sampling location")
plots <- if (has_sex) list(pA, pB, pC, pD, pE, pF) else list(pA, pB, pC, pD, pF)   # analisis hanya autosom: panel sex hanya bila datanya ada

png(paste0(out, ".png"), width = 17, height = 10.4, units = "in", res = 600)
# baris judul tersendiri (judul keseluruhan tidak lagi menimpa judul panel B)
grid::grid.newpage(); grid::pushViewport(grid::viewport(layout = grid::grid.layout(3, 3, heights = grid::unit(c(0.4, 1, 1), c("in", "null", "null")))))
for (i in seq_along(plots)) print(plots[[i]], vp = grid::viewport(layout.pos.row = (i - 1) %/% 3 + 2, layout.pos.col = (i - 1) %% 3 + 1))
if (nzchar(ttl)) { grid::pushViewport(grid::viewport(layout.pos.row = 1, layout.pos.col = 1:3))
  grid::grid.text(ttl, gp = grid::gpar(fontsize = 12, fontface = "bold")); grid::popViewport() }
dev.off()
for (i in seq_along(plots)) ggsave(sprintf("%s_%s.png", out, LETTERS[i]), plots[[i]], width = 7, height = 4.6, dpi = 600)

# ---------------- uji kovariat ----------------
r2p <- function(y, x) { ok <- !is.na(x) & !is.na(y); x <- x[ok]; y <- y[ok]
  if (length(unique(x)) < 2 || length(y) < 4) return(c(NA, NA))
  f <- if (is.numeric(x)) lm(y ~ x) else lm(y ~ factor(x)); s <- summary(f)
  c(s$r.squared, pf(s$fstatistic[1], s$fstatistic[2], s$fstatistic[3], lower.tail = FALSE)) }
covs <- c(Group = "Group", Source = "Source", SeqRun = "SeqRun", MeanDepth = "MeanDepth", Sex = "Sex", Location = "Location")
if (!has_sex) covs <- covs[names(covs) != "Sex"]
res <- do.call(rbind, lapply(paste0("PC", 1:min(4, n_pc)), function(pc) do.call(rbind, lapply(names(covs), function(cv) {
  a <- r2p(d[[pc]], d[[covs[cv]]])
  data.frame(PC = pc, pct_variance = round(pct[as.integer(sub("PC", "", pc))], 2), covariate = cv, samples = "all",
             R2 = round(a[1], 3), p = signif(a[2], 3))
}))))
m <- d[madura, ]
if (nrow(m) > 5) {
  adj <- do.call(rbind, lapply(paste0("PC", 1:min(4, n_pc)), function(pc) do.call(rbind, lapply(if (has_sex) c("SeqRun", "MeanDepth", "Sex") else c("SeqRun", "MeanDepth"), function(cv) {
    x <- m[[cv]]; ok <- !is.na(x) & !is.na(m[[pc]])
    if (cv == "Sex") ok <- ok & m$Sex != "Unknown"
    mm <- m[ok, ]
    if (length(unique(mm[[cv]])) < 2 || length(unique(mm$Group)) < 2) return(NULL)
    f0 <- lm(mm[[pc]] ~ mm$Group)
    f1 <- if (is.numeric(mm[[cv]])) lm(mm[[pc]] ~ mm$Group + mm[[cv]]) else lm(mm[[pc]] ~ mm$Group + factor(mm[[cv]]))
    a <- anova(f0, f1)
    data.frame(PC = pc, pct_variance = round(pct[as.integer(sub("PC", "", pc))], 2), covariate = paste0(cv, " | adjusted for STM/PTM"),
               samples = "Madura only", R2 = round(summary(f1)$r.squared - summary(f0)$r.squared, 3), p = signif(a$`Pr(>F)`[2], 3))
  }))))
  res <- rbind(res, adj)
  # STM vs PTM: tumpang tindih penuh dengan lokasi (dicatat eksplisit)
  tab <- table(m$Group, m$Location)
  write.table(as.data.frame.matrix(tab), paste0(out, "_group_by_location.tsv"), sep = "\t", quote = FALSE)
}
write.table(res, paste0(out, "_tests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(res)
