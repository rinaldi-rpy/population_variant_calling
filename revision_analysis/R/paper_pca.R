# PCA gaya paper (diadaptasi dari PCA_fix_analysis.r milik penulis)
# - warna + bentuk = "Bangsa: Breed" dari meta_data.csv (kolom ID, Breed, Bangsa)
# - % varians: "trace" (terhadap total varians, versi revisi) atau "top" (terhadap jumlah PC yang dihitung, cara paper lama)
# Argumen: eigenvec eigenval meta_csv|NA sample_info out_prefix pct_mode(trace|top) trace_file|NA
args <- commandArgs(TRUE)
eigenvec_path <- args[1]; eigenval_path <- args[2]; meta_path <- args[3]; sinfo_path <- args[4]
out <- args[5]; pct_mode <- ifelse(length(args) >= 6, args[6], "trace"); trace_path <- ifelse(length(args) >= 7, args[7], "NA")
suppressPackageStartupMessages(library(ggplot2))

source_meta <- function(meta_path, sinfo_path) {
  if (!is.na(meta_path) && meta_path != "NA" && file.exists(meta_path)) {
    m <- read.csv(meta_path, stringsAsFactors = FALSE, check.names = FALSE, fileEncoding = "UTF-8-BOM")
    names(m) <- trimws(names(m))
    stopifnot(all(c("ID", "Breed", "Bangsa") %in% names(m)))
    m <- m[, c("ID", "Breed", "Bangsa")]
  } else {
    si <- read.delim(sinfo_path, stringsAsFactors = FALSE)
    br <- c(STM = "Sonok-Type", PTM = "Production-Type", Bos_javanicus = "Javan Banteng", Bos_indicus = "Bos indicus")
    bg <- c(STM = "Bos taurus indicus x javanicus (Madura)", PTM = "Bos taurus indicus x javanicus (Madura)",
            Bos_javanicus = "Bos javanicus", Bos_indicus = "Bos indicus")
    m <- data.frame(ID = si$ID, Breed = unname(br[si$group]), Bangsa = unname(bg[si$group]), stringsAsFactors = FALSE)
    message("meta_data.csv tidak ada -> Breed/Bangsa diturunkan dari sample_info")
  }
  m$ID <- trimws(m$ID); m$Breed <- trimws(m$Breed); m$Bangsa <- trimws(m$Bangsa)
  m[!duplicated(m$ID), ]
}
meta <- source_meta(meta_path, sinfo_path)

eig <- read.table(eigenvec_path, header = FALSE, stringsAsFactors = FALSE)
n_pc <- ncol(eig) - 2
colnames(eig) <- c("FID", "IID", paste0("PC", seq_len(n_pc)))
eigval <- scan(eigenval_path, quiet = TRUE)
tr <- if (trace_path != "NA" && file.exists(trace_path)) scan(trace_path, quiet = TRUE) else NA
pct_top <- eigval / sum(eigval) * 100
pct_tr  <- if (is.finite(tr)) eigval / tr * 100 else rep(NA, length(eigval))
pct <- if (pct_mode == "trace" && is.finite(tr)) pct_tr else pct_top
write.table(data.frame(PC = paste0("PC", seq_along(eigval)), eigenvalue = eigval,
                       pct_of_total_variance = round(pct_tr, 2), pct_of_computed_PCs_paper_method = round(pct_top, 2)),
            paste0(out, "_variance.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

dat <- merge(eig, meta, by.x = "IID", by.y = "ID", all.x = TRUE)
miss <- dat[is.na(dat$Breed) | is.na(dat$Bangsa), "IID"]
if (length(miss)) message("Sampel tanpa metadata (", length(miss), "): ", paste(head(miss, 10), collapse = ", "))
dat$Breed[is.na(dat$Breed)] <- "Unknown"; dat$Bangsa[is.na(dat$Bangsa)] <- "Unknown"
dat$LegendGroup <- paste0(dat$Bangsa, ": ", dat$Breed)
dat$LegendGroup <- factor(dat$LegendGroup, levels = unique(dat$LegendGroup[order(dat$Bangsa, dat$Breed)]))

shape_map_breed <- c(Gir = 16, Hariana = 17, "Javan Banteng" = 15, "Sonok-Type" = 3, "Production-Type" = 0,
                     Nelore = 8, RedSindhi = 1, "Red Sindhi" = 1, Tharparkar = 2)
extra <- setdiff(unique(as.character(dat$Breed)), names(shape_map_breed))
shape_map_breed <- c(shape_map_breed, setNames(c(4, 5, 6, 7, 9, 10, 11, 12)[seq_along(extra)], extra))
shape_map_group <- setNames(shape_map_breed[as.character(dat$Breed)], as.character(dat$LegendGroup))
shape_map_group <- shape_map_group[!duplicated(names(shape_map_group))]
# warna tetap per Breed (sama di PCA global & PCA Madura): urutan kanonik -> palet ggplot default
breed_order <- c("Gir", "Hariana", "Nelore", "RedSindhi", "Red Sindhi", "Tharparkar", "Javan Banteng", "Production-Type", "Sonok-Type")
breed_order <- c(breed_order[breed_order != "Red Sindhi"], setdiff(unique(as.character(dat$Breed)), breed_order))
col_breed <- setNames(scales::hue_pal()(length(breed_order)), breed_order); col_breed["Red Sindhi"] <- col_breed["RedSindhi"]
col_map_group <- setNames(col_breed[as.character(dat$Breed)], as.character(dat$LegendGroup))
col_map_group <- col_map_group[!duplicated(names(col_map_group))]

lab <- function(i) sprintf("PC%d (%.2f%%)", i, pct[i])
mk <- function(a, b, file) {
  p <- ggplot(dat, aes(.data[[paste0("PC", a)]], .data[[paste0("PC", b)]])) +
    geom_point(aes(color = LegendGroup, shape = LegendGroup), size = 3, alpha = 0.9, na.rm = TRUE) +
    scale_shape_manual(values = shape_map_group, drop = FALSE) +
    scale_color_manual(values = col_map_group, drop = FALSE) +
    labs(x = lab(a), y = lab(b), color = "Species: Breed", shape = "Species: Breed") +
    theme_bw()
  ggsave(paste0(out, file, ".png"), p, width = 8, height = 5, dpi = 600)
  ggsave(paste0(out, file, ".pdf"), p, width = 8, height = 5)
}
mk(1, 2, "")
if (n_pc >= 4) mk(3, 4, "_PC3_PC4")
cat("selesai:", out, "| % varians =", pct_mode, "\n")
