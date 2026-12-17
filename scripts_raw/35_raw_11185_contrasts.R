# 11,184.7 Da leads the RAW CRKp/CSKp discriminants and is also a stable
# KPC/NDM feature (Table S5 Part B), so part of the CRKp/CSKp contrast may
# reflect KPC carriage. Cliff's delta of each class against CSKp, on the same
# unit as the biomarker analysis (strain x protocol, Site A).
suppressPackageStartupMessages(library(data.table))

OBJ <- "resultados/RAW_modular/objects"
OUT <- "resultados/RAW_modular/tables/tophat_biomarkers"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
TARGET <- 11184.7

cliffs_delta <- function(x, y) {
  if (!length(x) || !length(y)) return(NA_real_)
  sum(outer(x, y, function(a, b) sign(a - b))) / (length(x) * length(y))
}

ds <- readRDS(file.path(OBJ, "raw_peak_strain_treatment_dataset.rds"))
m <- as.data.table(ds$metadata); X <- ds$matrix; D <- ds$detected
mz <- as.numeric(colnames(X))
j <- which.min(abs(mz - TARGET))
cat(sprintf("bin: %.1f Da (target %.1f)\n", mz[j], TARGET))
cat(sprintf("unit: %d strain x protocol observations, sites: %s\n",
            nrow(m), paste(unique(m$source_lab), collapse = ",")))

v <- X[, j]; d <- D[, j]
grp <- function(k) which(m$mechanism == k)
sen <- grp("SEN")

rows <- rbindlist(lapply(list(
  c("CRKp (all)", "RES"), c("KPC", "KPC"), c("NDM", "NDM"),
  c("KPC+NDM", "KPC-NDM")), function(g) {
  i <- if (g[2] == "RES") which(m$label_res_sen == "RES") else grp(g[2])
  data.table(contrast = paste0(g[1], " vs CSKp"), n_pos = length(i), n_neg = length(sen),
             delta = round(cliffs_delta(v[i], v[sen]), 3),
             p = signif(wilcox.test(v[i], v[sen], exact = FALSE)$p.value, 3),
             prevalence_pos = round(mean(d[i]), 3), prevalence_neg = round(mean(d[sen]), 3))
}))
kn <- data.table(contrast = "KPC vs NDM", n_pos = length(grp("KPC")), n_neg = length(grp("NDM")),
                 delta = round(cliffs_delta(v[grp("KPC")], v[grp("NDM")]), 3),
                 p = signif(wilcox.test(v[grp("KPC")], v[grp("NDM")], exact = FALSE)$p.value, 3),
                 prevalence_pos = round(mean(d[grp("KPC")]), 3), prevalence_neg = round(mean(d[grp("NDM")]), 3))
res <- rbind(rows, kn)
print(res)
fwrite(res, file.path(OUT, "contrasts_11185.csv"))
