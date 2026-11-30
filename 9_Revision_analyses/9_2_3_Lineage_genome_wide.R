#!/usr/bin/env Rscript

# ============================================================
# Positive control of the lineage comparison.
#
# Applies the comparison of 9_2_2_Lineage_selectivity.R (gene effect in
# the ovarian epithelial tumor lines, and in the high-grade serous subset,
# against all other lines; one-sided Wilcoxon test) to every gene of the
# release, with BH adjustment and ranks over all genes. Known lineage
# transcription factors of serous carcinoma (PAX8, SOX17, MECOM, WT1)
# show whether the comparison detects lineage dependencies, and the ranks
# place the candidates among all genes.
#
# Input:  DepMap Model.csv and CRISPRGeneEffect.csv (DEPMAP_DIR),
#         6_Depmap_ovary/6_3_2_candidate_regulators.tsv
# Output (9_Revision_analyses/prioritization/):
#         lineage_selectivity_genome.tsv
# ============================================================

suppressMessages(library(data.table))
BASE    <- Sys.getenv("OVARY_SIGNATURES", "~/Ovary_signatures")  # project data root
DEPMAP  <- Sys.getenv("DEPMAP_DIR", file.path(BASE, "data/depmap_24Q4"))
OUT_DIR <- file.path(BASE, "9_Revision_analyses/prioritization")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
model <- fread(file.path(DEPMAP, "Model.csv"))
ge <- fread(file.path(DEPMAP, "CRISPRGeneEffect.csv")); setnames(ge, 1, "ModelID")
gm <- as.matrix(ge[, -1]); rownames(gm) <- ge$ModelID; colnames(gm) <- toupper(sub(" \\(\\d+\\)$", "", colnames(gm)))
ovm <- model[OncotreePrimaryDisease == "Ovarian Epithelial Tumor" & ModelID %in% rownames(gm)]
ov <- rownames(gm) %in% ovm$ModelID; hg <- rownames(gm) %in% ovm[OncotreeSubtype == "High-Grade Serous Ovarian Cancer"]$ModelID
tab <- rbindlist(lapply(colnames(gm), function(g) { x <- gm[ov, g]; y <- gm[!ov, g]; h <- gm[hg, g]
  data.table(gene = g, median_ovarian = median(x, na.rm = TRUE), median_other = median(y, na.rm = TRUE), median_HGSOC = median(h, na.rm = TRUE),
    pct_dependent_ovarian = 100 * mean(x < -0.5, na.rm = TRUE), pct_dependent_all = 100 * mean(gm[, g] < -0.5, na.rm = TRUE),
    p_stronger_in_ovarian = wilcox.test(x, y, alternative = "less")$p.value, p_HGSOC_stronger = wilcox.test(h, y, alternative = "less")$p.value) }))
tab[, delta := median_ovarian - median_other]
tab[, `:=`(padj_genome = p.adjust(p_stronger_in_ovarian, "BH"), rank_genome = frank(p_stronger_in_ovarian, ties.method = "min"),
           padj_HGSOC_genome = p.adjust(p_HGSOC_stronger, "BH"), rank_HGSOC_genome = frank(p_HGSOC_stronger, ties.method = "min"))]
fwrite(tab[order(rank_genome)], file.path(OUT_DIR, "lineage_selectivity_genome.tsv"), sep = "\t")
cat("genes:", nrow(tab), "| BH < 0.05, stronger in ovarian lines:", sum(tab$padj_genome < 0.05), "| in high-grade serous lines:", sum(tab$padj_HGSOC_genome < 0.05), "\n")
ctl <- c("PAX8", "SOX17", "WT1", "MECOM"); cand <- fread(file.path(BASE, "6_Depmap_ovary/6_3_2_candidate_regulators.tsv"))[candidate == TRUE]$gene
# lineage controls: BH over the four, as done over the candidates
tc <- tab[gene %in% ctl]; tc[, `:=`(padj_4 = p.adjust(p_stronger_in_ovarian, "BH"), padj_HGSOC_4 = p.adjust(p_HGSOC_stronger, "BH"))]
show <- function(d) print(d[order(rank_genome), .(gene, ov = round(median_ovarian, 2), other = round(median_other, 2), hgsoc = round(median_HGSOC, 2), delta = round(delta, 2),
  pct_ov = round(pct_dependent_ovarian), pct_all = round(pct_dependent_all), p = signif(p_stronger_in_ovarian, 2), padj_genome = signif(padj_genome, 2), rank_genome,
  pH = signif(p_HGSOC_stronger, 2), padjH_genome = signif(padj_HGSOC_genome, 2), rankH = rank_HGSOC_genome)])
cat("\nLineage controls:\n"); show(tc); print(tc[, .(gene, padj_4 = signif(padj_4, 2), padj_HGSOC_4 = signif(padj_HGSOC_4, 2))])
cat("\nCandidates:\n"); show(tab[gene %in% cand])
cat("\nTop 20 genes:\n"); show(tab[rank_genome <= 20])
