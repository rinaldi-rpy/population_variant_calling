# Ringkasan keragaman genetik: Ho/He populasi, F & Ho individu, pi window, Tajima's D
# Argumen: dir (06_diversity)
args <- commandArgs(TRUE); D <- args[1]
fp <- function(...) file.path(D, ...)
rd <- function(f, ...) if (requireNamespace("data.table", quietly = TRUE)) as.data.frame(data.table::fread(f, ...)) else read.table(f, header = TRUE, ...)

hwe_mean <- function(f) { # rata-rata O(HET), E(HET) baris TEST==ALL, tanpa memuat seluruh file
  cmd <- sprintf("awk 'NR>1 && $3 ~ /^ALL/{n++; o+=$7; e+=$8; if($8>0)p++} END{if(n==0){print \"0 NA NA 0\"; exit} printf \"%%d %%.5f %%.5f %%d\\n\", n, o/n, e/n, p}' %s", shQuote(f))
  suppressWarnings(as.numeric(strsplit(system(cmd, intern = TRUE)[1], " ")[[1]]))
}
res <- list(); add <- function(m, s, p, s9 = NA, pv = NA, note = "") res[[length(res) + 1]] <<-
  data.frame(metric = m, STM = s, PTM = p, STM_down9 = s9, p_value = pv, note = note)

hS <- hwe_mean(fp("hwe_STM.hwe")); hP <- hwe_mean(fp("hwe_PTM.hwe"))
add("SNPs (HQ, Madura-polymorphic)", hS[1], hP[1])
add("SNPs polymorphic within population", hS[4], hP[4])
add("mean observed heterozygosity Ho", round(hS[2], 4), round(hP[2], 4), note = "over all HQ SNPs")
add("mean expected heterozygosity He", round(hS[3], 4), round(hP[3], 4), note = "over all HQ SNPs")

het <- function(P) { h <- read.table(fp(sprintf("het_%s.het", P)), header = TRUE, check.names = FALSE)
  data.frame(ID = h$IID, group = P, Ho_ind = 1 - h[["O(HOM)"]] / h[["N(NM)"]], F_hom = h$F) }
hi <- rbind(het("STM"), het("PTM"))
write.table(hi, fp("individual_heterozygosity.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
for (v in c("Ho_ind", "F_hom")) {
  s <- hi[hi$group == "STM", v]; p <- hi[hi$group == "PTM", v]
  add(paste0("individual ", v, " mean (SD)"), sprintf("%.4f (%.4f)", mean(s), sd(s)), sprintf("%.4f (%.4f)", mean(p), sd(p)),
      pv = signif(wilcox.test(s, p)$p.value, 3), note = "Mann-Whitney")
}

pi <- lapply(c(STM = "STM", PTM = "PTM", STMdown9 = "STMdown9"), function(P) rd(fp(sprintf("pi_%s.windowed.pi", P))))
key <- function(x) paste(x$CHROM, x$BIN_START)
mS <- merge(transform(pi$STM, k = key(pi$STM))[, c("k", "PI")], transform(pi$PTM, k = key(pi$PTM))[, c("k", "PI")], by = "k")
m9 <- merge(transform(pi$STMdown9, k = key(pi$STMdown9))[, c("k", "PI")], transform(pi$PTM, k = key(pi$PTM))[, c("k", "PI")], by = "k")
add("nucleotide diversity pi, mean of 50-kb windows (x1e-3)", round(mean(pi$STM$PI) * 1e3, 4), round(mean(pi$PTM$PI) * 1e3, 4),
    round(mean(pi$STMdown9$PI) * 1e3, 4), signif(wilcox.test(mS$PI.x, mS$PI.y, paired = TRUE)$p.value, 3),
    "paired Wilcoxon over windows (STM vs PTM); variant sites only")
add("nucleotide diversity pi, median (x1e-3)", round(median(pi$STM$PI) * 1e3, 4), round(median(pi$PTM$PI) * 1e3, 4),
    round(median(pi$STMdown9$PI) * 1e3, 4), signif(wilcox.test(m9$PI.x, m9$PI.y, paired = TRUE)$p.value, 3),
    "p = STM_down9 vs PTM")

td <- lapply(c(STM = "STM", PTM = "PTM"), function(P) { x <- rd(fp(sprintf("tajima_%s.Tajima.D", P))); x[is.finite(x$TajimaD), ] })
add("Tajima's D mean (50-kb windows)", round(mean(td$STM$TajimaD), 3), round(mean(td$PTM$TajimaD), 3),
    note = "negative = excess rare alleles; positive = bottleneck/balancing")
add("Tajima's D median", round(median(td$STM$TajimaD), 3), round(median(td$PTM$TajimaD), 3))

out <- do.call(rbind, res)
write.table(out, fp("diversity_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(out)

if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  pd <- rbind(data.frame(group = "STM", PI = pi$STM$PI), data.frame(group = "PTM", PI = pi$PTM$PI),
              data.frame(group = "STM (n=9)", PI = pi$STMdown9$PI))
  p <- ggplot(pd, aes(group, PI * 1e3)) + geom_violin(fill = "grey85") + geom_boxplot(width = .15, outlier.size = .2) +
    labs(x = NULL, y = expression(pi ~ "(x" * 10^-3 * ", 50-kb windows)")) + theme_bw()
  ggsave(fp("pi_violin.png"), p, width = 5, height = 4, dpi = 300)
  tdd <- rbind(data.frame(group = "STM", D = td$STM$TajimaD), data.frame(group = "PTM", D = td$PTM$TajimaD))
  p <- ggplot(tdd, aes(D, fill = group)) + geom_density(alpha = .5) + labs(x = "Tajima's D") + theme_bw()
  ggsave(fp("tajimaD_density.png"), p, width = 5, height = 3.5, dpi = 300)
}
