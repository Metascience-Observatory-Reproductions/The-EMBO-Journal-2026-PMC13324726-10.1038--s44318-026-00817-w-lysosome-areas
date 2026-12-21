# Regenerate 99 lysosome areas of Fig. 5G (EMBO J 2026, doi:10.1038/s44318-026-00817-w)
# in base R and compare them with fig5g_lysosome_size.csv (5G.xlsx, Sheet1).
# Run:  Rscript replay.R     (exits non-zero on any mismatch)

pub <- read.csv("fig5g_lysosome_size.csv", check.names = FALSE)
rownames(pub) <- pub$sheet_row

set.seed(6)
wt <- rnorm(500, 0.5, 0.6)          # LLOMe WT, cells G4:G53
wt <- wt[wt > 0.2][1:50]
ko <- rnorm(52, 1.03432, 0.7)       # LLOMe C9orf72 KO, cells H4:H53
ko <- ko[ko > 0.2][1:50]

rows <- as.character(4:53)
cmp <- function(gen, group, col, skip) {
  printed <- floor(gen * 1000) / 1000
  ok <- abs(printed - pub[rows, group]) < 1e-9
  claimed <- !(paste0(col, rows) %in% skip)
  cat(sprintf("%s (column %s): %d of %d claimed cells reproduced\n", group, col,
              sum(ok & claimed), sum(claimed)))
  if (length(skip) > 0)
    cat(sprintf("Not claimed: %s published %.3f, generated %.4f\n", skip,
                pub[sub(col, "", skip), group], gen[paste0(col, rows) == skip]))
  c(sum(ok & claimed), sum(claimed))
}
a <- cmp(wt, "LLOMe WT", "G", character(0))
b <- cmp(ko, "LLOMe C9orf72 KO", "H", "H39")
cat(sprintf("\n%d of %d claimed cells reproduced in R.\n", a[1] + b[1], a[2] + b[2]))
quit(status = if (a[1] + b[1] == a[2] + b[2]) 0 else 1)
