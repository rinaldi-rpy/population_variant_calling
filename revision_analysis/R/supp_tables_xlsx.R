# Semua tabel suplemen (TSV/teks) -> satu workbook, satu sheet per file + sheet Index
# Argumen: tables_dir out.xlsx
args <- commandArgs(TRUE); D <- args[1]; out <- args[2]
fs <- sort(list.files(D, full.names = TRUE)); fs <- fs[!dir.exists(fs)]
rd <- function(f) {
  x <- tryCatch(read.delim(f, stringsAsFactors = FALSE, check.names = FALSE, quote = "", comment.char = ""), error = function(e) NULL)
  if (is.null(x) || ncol(x) < 2 || grepl("\\.(sh|txt)$", f)) x <- data.frame(text = readLines(f, warn = FALSE), stringsAsFactors = FALSE)
  x
}
sh <- lapply(fs, rd)
nm <- substr(sub("_.*", "", basename(fs)), 1, 31)                      # mis. TabS03a
nm <- make.unique(nm, sep = "_")
names(sh) <- nm
ix <- file.path(dirname(D), "SUPPLEMENTARY_INDEX.tsv")
if (file.exists(ix)) sh <- c(list(Index = read.delim(ix, stringsAsFactors = FALSE, check.names = FALSE, quote = "")), sh)
if (requireNamespace("writexl", quietly = TRUE)) writexl::write_xlsx(sh, out) else if (requireNamespace("openxlsx", quietly = TRUE)) openxlsx::write.xlsx(sh, out) else stop("writexl/openxlsx tidak ada")
cat("selesai:", out, length(sh), "sheet\n")
