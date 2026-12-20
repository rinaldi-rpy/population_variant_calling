# Statistik ROH per individu & kelompok, kelas panjang, F_ROH, uji non-parametrik/permutasi, effect size, CI
# Argumen: hom fam sample_info autosome_length_bp unrelated_list(or NA) out_prefix
args <- commandArgs(TRUE)
hom <- read.table(args[1], header = TRUE, stringsAsFactors = FALSE)
fam <- read.table(args[2], stringsAsFactors = FALSE)
si  <- read.delim(args[3], stringsAsFactors = FALSE)
AL  <- as.numeric(args[4]); unrel <- if (args[5] != "NA" && file.exists(args[5])) readLines(args[5]) else NULL
out <- args[6]
set.seed(2026)

ids <- fam[[2]]
grp <- si$group[match(ids, si$ID)]; sex <- si$sex[match(ids, si$ID)]
hom$Mb <- hom$KB / 1000
br <- c(0.3, 1, 2, 4, 8, Inf); labs <- c("0.3-1", "1-2", "2-4", "4-8", ">8")
hom$class <- cut(hom$Mb, br, labels = labs, right = FALSE, include.lowest = TRUE)

ind <- do.call(rbind, lapply(seq_along(ids), function(i) {
  h <- hom[hom$IID == ids[i], ]; mb <- h$Mb
  r <- data.frame(ID = ids[i], group = grp[i], sex = sex[i], n_ROH = length(mb), total_Mb = sum(mb),
                  mean_Mb = if (length(mb)) mean(mb) else NA, median_Mb = if (length(mb)) median(mb) else NA,
                  min_Mb = if (length(mb)) min(mb) else NA, max_Mb = if (length(mb)) max(mb) else NA)
  for (k in labs) { r[[paste0("n_", k)]] <- sum(h$class == k); r[[paste0("Mb_", k)]] <- sum(mb[h$class == k]) }
  for (t in c(0.3, 1, 2, 4, 8)) r[[paste0("FROH_ge", t)]] <- sum(mb[mb >= t]) * 1e6 / AL
  r
}))
write.table(ind, paste0(out, "_per_individual.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

msd <- function(v, d = 3) sprintf(paste0("%.", d, "f ± %.", d, "f"), mean(v, na.rm = TRUE), sd(v, na.rm = TRUE))
gs <- do.call(rbind, lapply(c("STM", "PTM"), function(g) {
  x <- ind[ind$group == g, ]; seg <- hom$Mb[hom$IID %in% x$ID]
  data.frame(group = g, n = nrow(x), n_ROH_per_ind = msd(x$n_ROH, 1),
             n_ROH_per_ind_range = sprintf("%g–%g", min(x$n_ROH), max(x$n_ROH)),
             total_ROH_Mb_per_ind = msd(x$total_Mb, 2),
             mean_segment_Mb = msd(x$mean_Mb, 3),
             segment_length_range_Mb = if (length(seg)) sprintf("%.2f–%.2f", min(seg), max(seg)) else "NA",
             FROH_all = msd(x$FROH_ge0.3, 4), FROH_ge1Mb = msd(x$FROH_ge1, 4), FROH_ge2Mb = msd(x$FROH_ge2, 4),
             FROH_ge4Mb = msd(x$FROH_ge4, 4), FROH_ge8Mb = msd(x$FROH_ge8, 4),
             n_ind_with_ROH_ge1Mb = sum(x$FROH_ge1 > 0), n_ind_with_ROH_ge2Mb = sum(x$FROH_ge2 > 0),
             n_ind_with_ROH_ge4Mb = sum(x$FROH_ge4 > 0), n_ind_with_ROH_ge8Mb = sum(x$FROH_ge8 > 0))
}))
write.table(gs, paste0(out, "_group_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

cs <- do.call(rbind, lapply(c("STM", "PTM"), function(g) {
  h <- hom[hom$IID %in% ind$ID[ind$group == g], ]; n <- sum(ind$group == g)
  do.call(rbind, lapply(labs, function(k) data.frame(group = g, class_Mb = k, n_segments = sum(h$class == k),
    pct_segments = round(100 * mean(h$class == k), 2), mean_n_per_ind = round(sum(h$class == k) / n, 2),
    mean_Mb_per_ind = round(sum(h$Mb[h$class == k]) / n, 2))))
}))
write.table(cs, paste0(out, "_class_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

perm_p <- function(a, b, B = 10000) { o <- mean(b) - mean(a); z <- c(a, b); n <- length(a)
  d <- replicate(B, { s <- sample(z); mean(s[-(1:n)]) - mean(s[1:n]) }); (sum(abs(d) >= abs(o)) + 1) / (B + 1) }
boot_ci <- function(a, b, B = 5000) quantile(replicate(B, mean(sample(b, replace = TRUE)) - mean(sample(a, replace = TRUE))), c(.025, .975))
hedges <- function(a, b) { na <- length(a); nb <- length(b)
  sp <- sqrt(((na - 1) * var(a) + (nb - 1) * var(b)) / (na + nb - 2)); if (sp == 0) return(NA)
  (mean(b) - mean(a)) / sp * (1 - 3 / (4 * (na + nb) - 9)) }

vars <- c("n_ROH", "total_Mb", "mean_Mb", "FROH_ge0.3", "FROH_ge1", "FROH_ge2", "FROH_ge4")
rbind_fill <- function(l) { cols <- unique(unlist(lapply(l, names)))
  do.call(rbind, lapply(l, function(d) { for (cc in setdiff(cols, names(d))) d[[cc]] <- NA; d[cols] })) }
tst <- rbind_fill(lapply(vars, function(v) {
  a <- ind[[v]][ind$group == "STM"]; b <- ind[[v]][ind$group == "PTM"]; a[is.na(a)] <- 0; b[is.na(b)] <- 0
  if (var(c(a, b)) == 0) return(data.frame(variable = v, note = "no variation"))
  ci <- boot_ci(a, b)
  r <- data.frame(variable = v, mean_STM = signif(mean(a), 4), mean_PTM = signif(mean(b), 4),
    diff_PTM_minus_STM = signif(mean(b) - mean(a), 4), boot95CI_low = signif(ci[1], 4), boot95CI_high = signif(ci[2], 4),
    hedges_g = round(hedges(a, b), 3),
    shapiro_p_STM = if (length(unique(a)) > 2) signif(shapiro.test(a)$p.value, 3) else NA,
    shapiro_p_PTM = if (length(unique(b)) > 2) signif(shapiro.test(b)$p.value, 3) else NA,
    welch_t_p = signif(t.test(a, b)$p.value, 3),
    mann_whitney_p = signif(suppressWarnings(wilcox.test(a, b))$p.value, 3),
    permutation_p = signif(perm_p(a, b), 3), note = "")
  x <- ind[!is.na(ind$sex) & ind$sex %in% c("M", "F"), ]
  if (nrow(x) > 5 && length(unique(x$sex)) == 2) {
    co <- summary(lm(x[[v]] ~ x$group + x$sex))$coefficients
    r$lm_p_group_adj_sex <- signif(co[grep("group", rownames(co)), 4], 3)
    r$lm_p_sex <- signif(co[grep("sex", rownames(co)), 4], 3)
  }
  if (!is.null(unrel)) {
    au <- ind[[v]][ind$group == "STM" & ind$ID %in% unrel]; bu <- ind[[v]][ind$group == "PTM" & ind$ID %in% unrel]
    au[is.na(au)] <- 0; bu[is.na(bu)] <- 0
    r$mann_whitney_p_unrelated <- signif(suppressWarnings(wilcox.test(au, bu))$p.value, 3)
    r$n_unrelated <- paste0(length(au), "/", length(bu))
  }
  r
}))
write.table(tst, paste0(out, "_tests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(gs); print(tst)

if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  hom$group <- grp[match(hom$IID, ids)]
  p <- ggplot(hom, aes(Mb, fill = group)) + geom_histogram(binwidth = .1, position = "identity", alpha = .5) +
    scale_x_log10() + labs(x = "ROH segment length (Mb, log scale)", y = "Segments") + theme_bw()
  ggsave(paste0(out, "_length_distribution.png"), p, width = 6, height = 3.8, dpi = 300)
  lb <- do.call(rbind, lapply(labs, function(k) data.frame(ID = ind$ID, group = ind$group, class = k, Mb = ind[[paste0("Mb_", k)]])))
  lb$class <- factor(lb$class, levels = rev(labs)); short_id <- function(x) sub("_FKDN[0-9].*$", "", x)  # HL98_FKDN250108268-1A_22M7YGLT4 -> HL98 (label gambar)
  lb$ID <- factor(short_id(lb$ID), levels = short_id(ind$ID[order(ind$group, ind$total_Mb)]))
  p <- ggplot(lb, aes(ID, Mb, fill = class)) + geom_col() + facet_grid(. ~ group, scales = "free_x", space = "free_x") +
    labs(x = NULL, y = "Total ROH length (Mb)", fill = "ROH class (Mb)") + theme_bw(base_size = 9) +
    theme(axis.text.x = element_text(angle = 90))
  ggsave(paste0(out, "_per_individual_classes.png"), p, width = 8, height = 4, dpi = 300)
  p <- ggplot(ind, aes(group, FROH_ge0.3)) + geom_boxplot(outlier.shape = NA) + geom_jitter(width = .1) +
    labs(x = NULL, y = expression(F[ROH])) + theme_bw()
  ggsave(paste0(out, "_FROH_boxplot.png"), p, width = 3.5, height = 3.5, dpi = 300)
}
