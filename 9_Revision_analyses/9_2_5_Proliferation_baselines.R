#!/usr/bin/env Rscript

# ============================================================
# Proliferation-based baselines of the prioritization.
#
# How much of the candidate list is recovered by simpler procedures:
# (1) the enrichment test without the master regulator step (all regulons
# of the network); (2) proliferation genes of the consensus (MSigDB
# Hallmark E2F targets and G2/M checkpoint) in place of the highly
# dependent (HD) genes, drawn at random or restricted to those that are
# not dependencies; (3) no signature and no network: modulators that are
# expressed dependencies, ranked by the correlation of their expression
# with a proliferation score across the TCGA-OV tumors; (4) enrichment of
# each candidate regulon in HD-genes within the proliferation genes.
# Same functions and inputs as 9_2_1_Prioritization_sensitivity.R.
#
# Input:  5_MRA/core_mra.tsv, 5_MRA/cancer_ovary_regulon_300bt_p1e-8.rds,
#         5_MRA/ov_tcga_vst.tsv, 5_MRA/modulators_all_tf_tfc_mirna.txt,
#         6_Depmap_ovary/6_1_0_Dependency_DEG_core.tsv,
#         7_Figures/7_2_depmap_ovary_24Q4_646_cache.rds
# Output (9_Revision_analyses/prioritization/):
#         proliferation_baselines.tsv, proliferation_baselines_conditional.tsv,
#         proliferation_baselines_summary.tsv
# ============================================================

suppressMessages({library(dplyr); library(readr); library(data.table); library(msigdbr)})
set.seed(1)
BASE    <- Sys.getenv("OVARY_SIGNATURES", "~/Ovary_signatures")  # project data root
OUT_DIR <- file.path(BASE, "9_Revision_analyses/prioritization")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
B <- BASE
mra <- read_tsv(file.path(B, "5_MRA/core_mra.tsv"), show_col_types = FALSE)
sigr <- mra %>% filter(padj_emp <= 0.05) %>% arrange(desc(abs(NES)))
allregs <- readRDS(file.path(B, "5_MRA/cancer_ovary_regulon_300bt_p1e-8.rds"))
dep <- read_tsv(file.path(B, "6_Depmap_ovary/6_1_0_Dependency_DEG_core.tsv"), show_col_types = FALSE)
cache <- readRDS(file.path(B, "7_Figures/7_2_depmap_ovary_24Q4_646_cache.rds"))
med_all <- cache$crispr %>% group_by(gene) %>% summarise(med = median(dep, na.rm = TRUE), .groups = "drop")
med <- setNames(med_all$med, toupper(med_all$gene)); tpm <- cache$expr_tpm
targets <- lapply(allregs, function(x) toupper(names(x$tfmode)))
univ <- intersect(unique(dep$gene), unique(unlist(targets[sigr$TF]))); N <- length(univ)
fis <- function(hd, regset) { tg <- lapply(targets[regset], intersect, univ); M <- lengths(tg); hd <- intersect(hd, univ)
  k <- vapply(tg, function(g) sum(g %in% hd), 0L); p <- phyper(k - 1, M, N - M, length(hd), lower.tail = FALSE)
  data.frame(reg = regset, k = k, p = p, padj = p.adjust(p, "BH")) }
okdep <- function(g) g[!is.na(med[g]) & med[g] <= -0.5 & !is.na(tpm[g]) & tpm[g] >= 1]
enriq <- function(hd, regset = sigr$TF, top = sigr$TF[1:227]) { r <- fis(hd, regset); r$reg[r$reg %in% top & r$padj < 0.01 & r$k >= 10] }
hd1 <- intersect(dep$gene[dep$median_dep <= -1], univ)
enr0 <- enriq(hd1); cand <- sort(okdep(enr0)); nE <- length(enr0); nC <- length(cand); nH <- length(hd1); cat("reference: HD-genes", nH, "| enriched regulators", nE, "| candidates", nC, "\n")
filas <- list(); fila <- function(analysis, description, n_enriched, enriched_of_ref, n_candidates, candidates_of_ref, detail = "")
  filas[[length(filas) + 1]] <<- data.frame(analysis, description, n_enriched, enriched_of_reference = enriched_of_ref, n_candidates, candidates_of_reference = candidates_of_ref, detail)
fila("Reference", sprintf("Prioritization as reported (227 master regulators; %d HD-genes)", nH), nE, nE, nC, nC)

# 1. Without msVIPER: Fisher test over all regulons of the network, BH over all of them
e1 <- enriq(hd1, names(allregs), names(allregs)); c1 <- okdep(e1)
fila("No master regulator analysis", sprintf("Fisher test against the %d HD-genes over all 2,700 regulons of the network (BH over all), same dependency and expression filters", nH),
     length(e1), sum(enr0 %in% e1), length(c1), sum(cand %in% c1), paste("additional:", paste(sort(setdiff(c1, cand)), collapse = ", ")))

# 2. Proliferation genes in place of the HD-genes
h <- msigdbr(species = "Homo sapiens", collection = "H")
prol <- unique(toupper(h$gene_symbol[h$gs_name %in% c("HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT")]))
pall <- intersect(dep$gene[dep$direction == "up" & dep$gene %in% prol], univ)
pnd <- intersect(dep$gene[dep$direction == "up" & dep$median_dep > -0.5 & dep$gene %in% prol], univ)
cat("proliferation genes (E2F/G2M):", length(prol), "| up-regulated consensus genes among them:", length(pall), "| not dependencies (> -0.5):", length(pnd), "| HD-genes among them:", sum(hd1 %in% pall), "of", length(hd1), "\n")
e2 <- enriq(pnd); c2 <- okdep(e2)
fila("Non-dependent proliferation genes", sprintf("HD-genes replaced by the %d up-regulated consensus genes of the Hallmark E2F-target and G2/M-checkpoint sets with a median gene effect > -0.5", length(pnd)),
     length(e2), sum(enr0 %in% e2), length(c2), sum(cand %in% c2))
nl <- t(replicate(1000, { e <- enriq(sample(pall, min(nH, length(pall)))); c(enr = length(e), eref = sum(enr0 %in% e), cand = length(okdep(e)), cref = sum(cand %in% okdep(e))) }))
fila("Random proliferation genes", sprintf("HD-genes replaced by %d genes drawn at random from the %d up-regulated consensus genes of the same Hallmark sets (1,000 draws; medians)", min(nH, length(pall)), length(pall)),
     median(nl[, "enr"]), median(nl[, "eref"]), median(nl[, "cand"]), median(nl[, "cref"]), sprintf("enriched: 5th-95th percentile %d-%d; reference candidates recovered: %d-%d", quantile(nl[, "enr"], .05), quantile(nl[, "enr"], .95), quantile(nl[, "cref"], .05), quantile(nl[, "cref"], .95)))

# 3. Without signature or network: co-expression of the regulator with a proliferation score in TCGA-OV
vst <- fread(file.path(B, "5_MRA/ov_tcga_vst.tsv")); X <- as.matrix(vst[, -1]); rownames(X) <- toupper(vst$gene_symbol)
pg <- intersect(prol, rownames(X)); pscore <- colMeans(t(scale(t(X[pg, ]))), na.rm = TRUE)
mods <- intersect(intersect(toupper(readLines(file.path(B, "5_MRA/modulators_all_tf_tfc_mirna.txt"))), names(allregs)), rownames(X))
cp <- apply(X[mods, ], 1, function(v) suppressWarnings(cor(v, pscore, method = "spearman")))
dm <- okdep(mods); w <- wilcox.test(cp[cand], cp[setdiff(dm, cand)]); auc <- unname(w$statistic) / (length(cand) * length(setdiff(dm, cand)))
s5 <- dm[cp[dm] > 0.5]
cat("modulators with regulon and expression:", length(mods), "| expressed dependencies:", length(dm), "| AUC of the candidates by correlation with proliferation:", round(auc, 3), "p", signif(w$p.value, 3),
    "\n correlation of the candidates: median", round(median(cp[cand]), 2), "range", paste(round(range(cp[cand]), 2), collapse = " to "), "| all modulators: median", round(median(cp, na.rm = TRUE), 2), "\n")
fila("Co-expression with proliferation", sprintf("No signature and no network: the %d modulators that are expressed dependencies in ovarian lines, selected by a Spearman correlation > 0.5 with the mean expression of the E2F/G2M Hallmark genes across the TCGA-OV tumors", length(dm)),
     NA, NA, length(s5), sum(cand %in% s5), sprintf("AUC of the %d candidates against the other %d expressed dependencies by this correlation: %.2f", nC, length(dm) - nC, auc))
m2 <- mra %>% mutate(cp = cp[toupper(TF)]); rho <- cor(m2$NES, m2$cp, method = "spearman", use = "complete.obs")
cat("NES against correlation with proliferation (", sum(!is.na(m2$cp)), "regulons): rho =", round(rho, 3), "\n")

# 4. Conditional test: enrichment in HD-genes within the proliferation genes of the consensus
hdp <- intersect(hd1, pall)
cond <- bind_rows(lapply(cand, function(r) { inT <- pall %in% targets[[r]]; isH <- pall %in% hdp
  f <- fisher.test(table(factor(inT, c(TRUE, FALSE)), factor(isH, c(TRUE, FALSE))), alternative = "greater")
  data.frame(regulator = r, targets_among_proliferation_genes = sum(inT), HD_targets = sum(inT & isH), odds_ratio = round(unname(f$estimate), 2), p_value = signif(f$p.value, 3)) }))
cond$p_adj <- signif(p.adjust(cond$p_value, "BH"), 3); print(cond)
cat("conditional test (universe", length(pall), ", HD-genes", length(hdp), "): BH < 0.05 for", sum(cond$p_adj < 0.05), "of", nC, "| nominal p < 0.05 for", sum(cond$p_value < 0.05), "| odds ratios", min(cond$odds_ratio), "to", max(cond$odds_ratio), "\n")
fila("Conditional enrichment", sprintf("Enrichment of each candidate regulon in HD-genes tested within the %d up-regulated consensus proliferation genes (%d HD-genes); number of regulons with BH-adjusted p < 0.05", length(pall), length(hdp)),
     sum(cond$p_adj < 0.05), NA, NA, NA, sprintf("odds ratios %.2f to %.2f; nominal p < 0.05 for %d of %d", min(cond$odds_ratio), max(cond$odds_ratio), sum(cond$p_value < 0.05), nC))
out <- bind_rows(filas); print(out[, 1:6]); write_tsv(out, file.path(OUT_DIR, "proliferation_baselines.tsv")); write_tsv(cond, file.path(OUT_DIR, "proliferation_baselines_conditional.tsv"))
write_tsv(data.frame(statistic = c("spearman_NES_vs_proliferation_correlation", "n_regulons", "AUC_candidates", "n_expressed_dependency_modulators"), value = c(rho, sum(!is.na(m2$cp)), auc, length(dm))), file.path(OUT_DIR, "proliferation_baselines_summary.tsv"))
