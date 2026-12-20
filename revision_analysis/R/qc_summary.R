# Ringkasan kualitas SNP: dari varian mentah sampai dataset yang dipakai tiap analisis, per VCF dan per kelompok
# (R1: jumlah SNP akhir per analisis; R3-5: 32,6 vs 33,7 juta; R3-6: QC lengkap per tahap & per populasi)
# Argumen: OUTDIR
args <- commandArgs(TRUE); O <- args[1]; D <- file.path(O, "20_qc_summary")
suppressPackageStartupMessages(library(ggplot2))
rd <- function(f, ...) if (file.exists(f) && file.info(f)$size > 0) read.delim(f, stringsAsFactors = FALSE, check.names = FALSE, ...) else NULL
num <- function(x) suppressWarnings(as.numeric(x))

# ---------------- T1: aliran SNP per VCF & tahap (dari step 17) ----------------
q <- rd(file.path(O, "17_vcfqc/vcf_qc_summary_all.tsv"), header = FALSE)
used <- c("01" = "input (raw FreeBayes calls)", "02" = "ROH, ROH islands, Ho/He, pi, Tajima's D, population-specific SNPs",
          "03" = "F_ST, dAF, kinship/GRM, LD decay/Ne, XP-EHH, leave-one-out", "04" = "input to merge (shared sites)",
          "05" = "input", "06" = "after uniform site filters", "07" = "input to merge (shared sites)",
          "08" = "input (ARS-UCD1.2; liftover evaluation)", "09" = "after liftover to ARS-UCD2.0", "10" = "after uniform site filters",
          "11" = "input to merge (shared sites)", "12" = "merged, before merged filters", "13" = "merged, missing <= 5% & MAF >= 0.05",
          "14" = "union merge (paper method; supplementary comparison)", "15" = "Madura PCA & ADMIXTURE (LD-pruned)",
          "16" = "global PCA & ADMIXTURE (LD-pruned)")
if (!is.null(q)) {
  ds <- as.character(q[1, -1]); met <- q[-1, 1]; v <- q[-1, -1, drop = FALSE]
  get <- function(m) { i <- which(met == m); if (length(i)) num(unlist(v[i[1], ])) else rep(NA, length(ds)) }
  t1 <- data.frame(stage = substr(ds, 1, 2), dataset_stage = sub("^[0-9]+_", "", ds),
                   n_samples = get("n_samples"), all_records_incl_indels = get("all_records_incl_indels"),
                   SNP_records = get("SNP_records"), biallelic_SNPs = get("biallelic_SNPs"),
                   polymorphic_SNPs = get("n_biallelic_with_AN>0") - get("MAF_monomorphic"),
                   monomorphic_in_dataset = get("MAF_monomorphic"), `Ts/Tv` = get("Ts/Tv_biallelic"),
                   QUAL_median = get("QUAL_median"), `pct_QUAL>20` = get("pct_QUAL>20"),
                   siteDP_median = get("siteDP_median"), `pct_siteDP>4` = get("pct_siteDP>4"),
                   mean_site_missing = get("mean_site_missing"), `pct_sites_callrate>=90` = get("pct_sites_callrate>=90"),
                   `MAF<0.05` = get("MAF_<0.01") + get("MAF_0.01-0.05"), `MAF>=0.05` = get("MAF_0.05-0.1") + get("MAF_0.1-0.2") + get("MAF_0.2-0.5"),
                   check.names = FALSE)
  t1$used_in <- unname(used[t1$stage]); t1$used_in[is.na(t1$used_in)] <- ""
  t1 <- t1[order(t1$stage), ]
  write.table(t1, file.path(D, "TableS_SNP_flow_per_VCF.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

# ---------------- T2: tahap filter Madura + jumlah SNP polimorfik per kelompok ----------------
fc <- rd(file.path(O, "02_filter/filter_counts.tsv"))
gc <- rd(file.path(D, "madura_snps_by_group.tsv"))
if (!is.null(fc)) {
  t2 <- fc; t2$polymorphic_STM <- NA; t2$polymorphic_PTM <- NA; t2$polymorphic_both <- NA
  t2$segregating_only_STM <- NA; t2$segregating_only_PTM <- NA; t2$fixed_differences <- NA
  if (!is.null(gc)) for (k in seq_len(nrow(gc))) {
    i <- switch(gc$stage[k], raw = which(t2$step == 1), HQ = which(t2$step == 5), MAF = which(t2$step == 6), integer(0))
    if (length(i)) t2[i, c("polymorphic_STM", "polymorphic_PTM", "polymorphic_both", "segregating_only_STM", "segregating_only_PTM", "fixed_differences")] <-
      gc[k, c("polymorphic_STM", "polymorphic_PTM", "polymorphic_both", "segregating_only_STM", "segregating_only_PTM", "fixed_difference")]
  }
  t2$pct_of_previous <- c(NA, round(100 * t2$n_variants[-1] / t2$n_variants[-nrow(t2)], 2))
  t2$pct_of_biallelic_SNPs <- round(100 * t2$n_variants / t2$n_variants[t2$step == 1][1], 2)
  write.table(t2, file.path(D, "TableS_Madura_filter_steps_by_group.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

# ---------------- T3: kualitas per kelompok ----------------
ps <- rd(file.path(O, "17_vcfqc/per_sample_qc_all.tsv"))
dp <- { b <- rd(file.path(O, "01_bamqc/per_sample_depth_best.tsv")); if (is.null(b)) rd(file.path(O, "01_bamqc/per_sample_depth_from_VCF.tsv")) else b }
glab <- c(STM = "STM", PTM = "PTM", Bos_javanicus = "B. javanicus", Bos_indicus = "B. indicus")
msd <- function(x, d = 4) { x <- num(x); x <- x[is.finite(x)]; if (!length(x)) "NA" else sprintf(paste0("%.", d, "f ± %.", d, "f"), mean(x), if (length(x) > 1) sd(x) else 0) }
own_final <- c(STM = "02_Madura_final_HQ", PTM = "02_Madura_final_HQ", Bos_javanicus = "06_Bjavanicus_filtered", Bos_indicus = "10_Bindicus_filtered")
own_raw   <- c(STM = "01_Madura_raw_FreeBayes", PTM = "01_Madura_raw_FreeBayes", Bos_javanicus = "05_Bjavanicus_input", Bos_indicus = "08_Bindicus_input_ARS-UCD1.2")
merged <- "13_Merged_final"
if (!is.null(ps)) {
  t3 <- do.call(rbind, lapply(names(glab), function(g) {
    a <- ps[which(ps$group == g & ps$dataset == own_raw[g]), ]; b <- ps[which(ps$group == g & ps$dataset == own_final[g]), ]; m <- ps[which(ps$group == g & ps$dataset == merged), ]
    depth <- if (g %in% c("STM", "PTM") && !is.null(dp)) dp$mean_DP[dp$group == g] else a$mean_depth; depth <- num(depth); depth[depth == 0] <- NA  # B. indicus VCF has no DP
    data.frame(group = glab[[g]], n_animals = max(nrow(a), nrow(b), nrow(m)),
               mean_depth_x = msd(depth, 2),
               `pct_sites_DP>=10` = if (g %in% c("STM", "PTM") && !is.null(dp)) msd(dp[["pct_sites_DP>=10"]][dp$group == g], 1) else "NA",
               called_SNPs_raw = msd(a$n_called_SNPs, 0), het_rate_raw = msd(a$het_rate), missing_rate_raw = msd(a$missing_rate),
               called_SNPs_final = msd(b$n_called_SNPs, 0), het_rate_final = msd(b$het_rate), missing_rate_final = msd(b$missing_rate),
               het_rate_merged_shared_sites = msd(m$het_rate), missing_rate_merged_shared_sites = msd(m$missing_rate),
               singletons_final = msd(b$n_singletons, 0), check.names = FALSE)
  }))
  if (!is.null(gc)) {
    h <- gc[gc$stage == "HQ", ]
    t3$polymorphic_SNPs_final <- c(h$polymorphic_STM, h$polymorphic_PTM, NA, NA)[seq_len(nrow(t3))]
    if (!is.null(q) && exists("t1")) {
      t3$polymorphic_SNPs_final[3] <- t1$polymorphic_SNPs[t1$stage == "06"][1]
      t3$polymorphic_SNPs_final[4] <- t1$polymorphic_SNPs[t1$stage == "10"][1]
    }
  }
  write.table(t3, file.path(D, "TableS_quality_per_group.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

  # uji STM vs PTM (kedalaman, heterozigositas, missing) -> relevan untuk ketimpangan coverage
  tst <- do.call(rbind, lapply(list(c("mean_depth", "depth"), c("het_rate", "het"), c("missing_rate", "missing")), function(v) {
    if (v[2] == "depth" && !is.null(dp)) { a <- num(dp$mean_DP[dp$group == "STM"]); b <- num(dp$mean_DP[dp$group == "PTM"]) }
    else { x <- ps[ps$dataset == own_final["STM"], ]; a <- num(x[[v[1]]][x$group == "STM"]); b <- num(x[[v[1]]][x$group == "PTM"]) }
    if (length(a) < 2 || length(b) < 2) return(NULL)
    data.frame(metric = v[1], STM = msd(a, 4), PTM = msd(b, 4), mann_whitney_p = signif(suppressWarnings(wilcox.test(a, b))$p.value, 3))
  }))
  if (!is.null(tst)) write.table(tst, file.path(D, "TableS_STM_vs_PTM_quality_tests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}

# ---------------- Gambar (theme_bw seperti gambar paper) ----------------
if (exists("t1")) {
  f <- t1[is.finite(t1$biallelic_SNPs), ]
  f$dataset <- ifelse(grepl("Madura", f$dataset_stage), "Madura (this study)", ifelse(grepl("Bjavanicus", f$dataset_stage), "B. javanicus",
               ifelse(grepl("Bindicus", f$dataset_stage), "B. indicus", "Merged dataset")))
  f$label <- factor(paste(f$stage, f$dataset_stage), levels = rev(paste(f$stage, f$dataset_stage)))
  p <- ggplot(f, aes(biallelic_SNPs, label, fill = dataset)) + geom_col(width = 0.7) +
    geom_text(aes(label = format(biallelic_SNPs, big.mark = ",")), hjust = -0.05, size = 2.8) +
    scale_x_log10(expand = expansion(mult = c(0, 0.25))) +
    labs(x = "Biallelic SNPs (log10)", y = NULL, fill = NULL, title = "SNP counts from raw calls to analysis datasets") +
    theme_bw(base_size = 10) + theme(legend.position = "bottom")
  ggsave(file.path(D, "FigureS_SNP_flow.png"), p, width = 10, height = 0.35 * nrow(f) + 2, dpi = 600)
}
if (!is.null(ps)) {
  x <- ps[ps$dataset == merged & ps$group %in% names(glab), ]
  if (!nrow(x)) x <- ps[ps$dataset %in% own_final & ps$group %in% names(glab), ]
  x$Group <- factor(glab[x$group], levels = glab)
  long <- rbind(data.frame(Group = x$Group, metric = "Heterozygosity rate", value = num(x$het_rate)),
                data.frame(Group = x$Group, metric = "Missing rate", value = num(x$missing_rate)))
  if (!is.null(dp)) long <- rbind(long, data.frame(Group = factor(dp$group, levels = names(glab), labels = glab)[dp$group %in% c("STM", "PTM")],
                                                   metric = "Mean depth (x)", value = num(dp$mean_DP[dp$group %in% c("STM", "PTM")])))
  long <- long[!is.na(long$Group), ]
  p <- ggplot(long, aes(Group, value)) + geom_boxplot(outlier.shape = NA, fill = "grey90") +
    geom_jitter(aes(shape = Group), width = 0.12, size = 1.8) +
    scale_shape_manual(values = c(STM = 3, PTM = 0, "B. javanicus" = 15, "B. indicus" = 16), guide = "none") +
    facet_wrap(~metric, scales = "free_y") + labs(x = NULL, y = NULL, title = "Per-animal quality by group",
    caption = "Heterozygosity & missing rate on the merged shared-site dataset; depth from FORMAT/DP (this study only)") +
    theme_bw(base_size = 10)
  ggsave(file.path(D, "FigureS_quality_per_group.png"), p, width = 10, height = 4, dpi = 600)
}
cat("selesai: ringkasan QC di", D, "\n")
