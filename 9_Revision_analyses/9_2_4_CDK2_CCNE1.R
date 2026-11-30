#!/usr/bin/env Rscript

# ============================================================
# CDK2 dependency in relation to CCNE1 (DepMap).
#
# Relates the CDK2 gene effect to the relative copy number of CCNE1
# (OmicsCNGene.csv; 1 = mean ploidy; amplified: >= 2) and to its expression
# (log2(TPM + 1)): Spearman correlations and one-sided Wilcoxon test between
# amplified and non-amplified lines, in the ovarian epithelial tumor lines,
# the high-grade serous subset, all lines and the non-ovarian lines; and
# whether the ovarian selectivity of CDK2 remains among non-amplified lines.
#
# Input:  DepMap Model.csv, CRISPRGeneEffect.csv, OmicsCNGene.csv and
#         OmicsExpressionProteinCodingGenesTPMLogp1.csv (DEPMAP_DIR)
# Output (9_Revision_analyses/prioritization/):
#         cdk2_ccne1_tests.tsv, cdk2_ccne1_ovarian_lines.tsv
# ============================================================

suppressMessages(library(data.table))
BASE    <- Sys.getenv("OVARY_SIGNATURES", "~/Ovary_signatures")  # project data root
DEPMAP  <- Sys.getenv("DEPMAP_DIR", file.path(BASE, "data/depmap_24Q4"))
OUT_DIR <- file.path(BASE, "9_Revision_analyses/prioritization")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
B <- DEPMAP; D <- DEPMAP
col <- function(f, g) { h <- names(fread(f, nrows = 0)); j <- which(sub(" \\(\\d+\\)$", "", h) == g); d <- fread(f, select = c(1, j)); setnames(d, c("ModelID", g)); d }
model <- fread(file.path(B, "Model.csv"))
d <- Reduce(function(a, b) merge(a, b, by = "ModelID", all.x = TRUE), list(
  setnames(col(file.path(B, "CRISPRGeneEffect.csv"), "CDK2"), "CDK2", "cdk2"), setnames(col(file.path(B, "CRISPRGeneEffect.csv"), "CCNE1"), "CCNE1", "ccne1_dep"),
  setnames(col(file.path(D, "OmicsCNGene.csv"), "CCNE1"), "CCNE1", "cn"), setnames(col(file.path(B, "OmicsExpressionProteinCodingGenesTPMLogp1.csv"), "CCNE1"), "CCNE1", "expr"),
  model[, .(ModelID, cell_line = StrippedCellLineName, OncotreeLineage, OncotreePrimaryDisease, OncotreeSubtype)]))
d[, `:=`(ov = OncotreePrimaryDisease == "Ovarian Epithelial Tumor", hgsoc = OncotreeSubtype == "High-Grade Serous Ovarian Cancer", amp = cn >= 2)]
cat("lines with CRISPR data:", nrow(d), "| with copy number:", sum(!is.na(d$cn)), "| ovarian:", sum(d$ov), "| ovarian with copy number:", sum(d$ov & !is.na(d$cn)), "\n")
cat("amplified (relative copy number >= 2): ovarian", sum(d$ov & d$amp, na.rm = TRUE), "of", sum(d$ov & !is.na(d$cn)), "| high-grade serous", sum(d$hgsoc & d$amp, na.rm = TRUE), "of", sum(d$hgsoc & !is.na(d$cn)),
    "| other lineages", sum(!d$ov & d$amp, na.rm = TRUE), "of", sum(!d$ov & !is.na(d$cn)), "\n")
prueba <- function(x, nombre) { x <- x[!is.na(cn) & !is.na(cdk2)]
  s <- suppressWarnings(cor.test(x$cn, x$cdk2, method = "spearman")); e <- suppressWarnings(cor.test(x$expr, x$cdk2, method = "spearman"))
  w <- if (sum(x$amp) >= 3) wilcox.test(x[amp == TRUE]$cdk2, x[amp == FALSE]$cdk2, alternative = "less")$p.value else NA_real_
  data.table(group = nombre, n = nrow(x), n_with_expression = sum(!is.na(x$expr)), n_amp = sum(x$amp), rho_cn = s$estimate, p_cn = s$p.value, rho_expr = e$estimate, p_expr = e$p.value,
    med_cdk2_amp = median(x[amp == TRUE]$cdk2), med_cdk2_noamp = median(x[amp == FALSE]$cdk2), pct_dep_amp = 100 * mean(x[amp == TRUE]$cdk2 < -0.5), pct_dep_noamp = 100 * mean(x[amp == FALSE]$cdk2 < -0.5), p_wilcox_amp_menor = w) }
res <- rbind(prueba(d[ov == TRUE], "Ovarian epithelial"), prueba(d[hgsoc == TRUE], "High-grade serous ovarian"), prueba(d, "All cell lines"), prueba(d[ov == FALSE], "Other lineages"))
print(res[, lapply(.SD, function(v) if (is.numeric(v)) signif(v, 3) else v)]); fwrite(res, file.path(OUT_DIR, "cdk2_ccne1_tests.tsv"), sep = "\t")
# Does the amplification account for the ovarian selectivity of CDK2?
x <- d[!is.na(cn) & !is.na(cdk2)]
cat("\nOvarian against the other lines (one-sided Wilcoxon): all lines", signif(wilcox.test(x[ov == TRUE]$cdk2, x[ov == FALSE]$cdk2, alternative = "less")$p.value, 3),
    "| non-amplified lines only", signif(wilcox.test(x[ov == TRUE & amp == FALSE]$cdk2, x[ov == FALSE & amp == FALSE]$cdk2, alternative = "less")$p.value, 3),
    "| medians of non-amplified ovarian/other lines", round(median(x[ov == TRUE & amp == FALSE]$cdk2), 2), round(median(x[ov == FALSE & amp == FALSE]$cdk2), 2), "\n")
cat("High-grade serous against the other lines: all lines", signif(wilcox.test(x[hgsoc == TRUE]$cdk2, x[ov == FALSE]$cdk2, alternative = "less")$p.value, 3),
    "| non-amplified lines only", signif(wilcox.test(x[hgsoc == TRUE & amp == FALSE]$cdk2, x[ov == FALSE & amp == FALSE]$cdk2, alternative = "less")$p.value, 3), "\n")
for (f in c("cdk2 ~ ov", "cdk2 ~ ov + log2(cn)", "cdk2 ~ ov + expr", "cdk2 ~ ov * log2(cn)")) { cat("\n", f, "\n"); print(round(coef(summary(lm(as.formula(f), x[cn > 0]))), 4)) }
cat("\nCCNE1 as a dependency: Spearman rho of copy number and gene effect in ovarian lines", signif(cor(x[ov == TRUE]$cn, x[ov == TRUE]$ccne1_dep, method = "spearman", use = "complete"), 3),
    "| all lines", signif(cor(x$cn, x$ccne1_dep, method = "spearman", use = "complete"), 3), "\n")
fwrite(d[ov == TRUE][order(-cn), .(ModelID, cell_line, OncotreeSubtype, CCNE1_relative_CN = round(cn, 2), CCNE1_amplified = amp, CCNE1_log2TPM = round(expr, 2), CDK2_effect = round(cdk2, 3), CCNE1_effect = round(ccne1_dep, 3))], file.path(OUT_DIR, "cdk2_ccne1_ovarian_lines.tsv"), sep = "\t")
print(d[ov == TRUE][order(-cn)][1:15, .(cell_line, OncotreeSubtype, cn = round(cn, 2), expr = round(expr, 2), cdk2 = round(cdk2, 2), ccne1_dep = round(ccne1_dep, 2))])
