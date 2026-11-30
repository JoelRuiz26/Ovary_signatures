#!/usr/bin/env Rscript

# ============================================================
# Sensitivity of the prioritization to the definition of the consensus.
#
# Repeats the prioritization (regulators above the elbow, enriched in the
# highly dependent genes of the consensus, themselves expressed
# dependencies) with alternative definitions of the consensus signature:
# the nominal thresholds of the original submission; only genes with the
# same direction in the three sources; without genes that change in the
# opposite direction in two or more GEO series; and with the GEO series
# integrated by a signed meta-analysis (weighted Stouffer combination or
# DerSimonian-Laird random effects) instead of RRA by direction.
# The network and the master regulators are those of the main analysis.
#
# Input:  2_DEG_GEO/DEGs_alldsets_GEO.rds, 2_DEG_GEO/GEO_ovarian_cancer_RRA_1row.rds,
#         0_DGE_GTEx/DE_full_OVARY_DESeq2_GTEx.rds, 1_DGE_AE/DE_full_OVARY_DESeq2_AE.rds,
#         3_Consensus_DGE_analysis/3_1_Core_signature/3_0_2_allgenes.tsv,
#         5_MRA/core_mra.tsv, 5_MRA/cancer_ovary_regulon_300bt_p1e-8.rds,
#         7_Figures/7_2_depmap_ovary_24Q4_646_cache.rds
# Output (9_Revision_analyses/prioritization/):
#         signature_definition_sensitivity.tsv, geo_signed_meta_analysis_genes.tsv
# ============================================================

suppressMessages({library(dplyr); library(readr); library(data.table)})
BASE    <- Sys.getenv("OVARY_SIGNATURES", "~/Ovary_signatures")  # project data root
OUT_DIR <- file.path(BASE, "9_Revision_analyses/prioritization")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
B <- BASE
de <- readRDS(file.path(B, "2_DEG_GEO/DEGs_alldsets_GEO.rds")); rra <- as.data.table(readRDS(file.path(B, "2_DEG_GEO/GEO_ovarian_cancer_RRA_1row.rds")))
n <- data.table(series = c("GSE14407", "GSE18520", "GSE27651", "GSE38666", "GSE40595", "GSE54388"), n1 = c(12, 53, 22, 18, 32, 16), n0 = c(12, 10, 6, 12, 6, 6))
n[, w := sqrt(4 * n1 * n0 / (n1 + n0))]; g <- de[[1]]$Gene.symbol; stopifnot(all(sapply(de, function(x) setequal(x$Gene.symbol, g))))
mat <- function(col) sapply(n$series, function(s) de[[s]][[col]][match(g, de[[s]]$Gene.symbol)])
tt <- mat("t"); pv <- mat("P.Value"); lfc <- mat("logFC"); z <- sign(tt) * qnorm(pv / 2, lower.tail = FALSE)
# Stouffer combination weighted by the effective size of each series
Z <- as.vector(z %*% n$w) / sqrt(sum(n$w^2))
# Random effects (DerSimonian-Laird) on the log fold change
se <- abs(lfc / tt); wi <- 1 / se^2; mu_f <- rowSums(wi * lfc) / rowSums(wi); Q <- rowSums(wi * (lfc - mu_f)^2)
tau2 <- pmax(0, (Q - 5) / (rowSums(wi) - rowSums(wi^2) / rowSums(wi))); wr <- 1 / (se^2 + tau2); mu_r <- rowSums(wr * lfc) / rowSums(wr); Zr <- mu_r * sqrt(rowSums(wr))
m <- data.table(gene = toupper(g), Z, p = 2 * pnorm(-abs(Z)), Zr, pr = 2 * pnorm(-abs(Zr)), n_up = rowSums(tt > 0), I2 = pmax(0, (Q - 5) / Q))
m[, `:=`(padj = p.adjust(p, "BH"), padj_r = p.adjust(pr, "BH"))]
rr <- rra[p_adj < 0.05, .(gene = toupper(gene), dir_rra = direction)]; m <- merge(m, rr, by = "gene", all.x = TRUE)
cat("GEO by RRA (BH < 0.05):", nrow(rr), "| up", sum(rr$dir_rra == "up"), "down", sum(rr$dir_rra == "down"), "\n")
x <- m[!is.na(dir_rra)]; x[, contra := fifelse(dir_rra == "up", 6L - n_up, n_up)]  # series against the RRA direction
cat("series against the RRA direction: 0:", sum(x$contra == 0), "| 1:", sum(x$contra == 1), "| >= 2:", sum(x$contra >= 2), "
")
cat("Stouffer BH < 0.05:", sum(m$padj < 0.05), "| random effects BH < 0.05:", sum(m$padj_r < 0.05), "
")
print(m[gene %in% c("PLK1", "CDK1", "AURKB", "CHEK1", "CDK2", "DNMT1", "PAX8", "FOXM1", "MYBL2"), .(gene, n_up, Z = round(Z, 2), padj = signif(padj, 2), Zr = round(Zr, 2), padj_r = signif(padj_r, 2), I2 = round(I2, 2), dir_rra)])

# Consensus and prioritization under each definition (GTEx and AE votes of the current run)
ag <- fread(file.path(B, "3_Consensus_DGE_analysis/3_1_Core_signature/3_0_2_allgenes.tsv")); ag[, gene := toupper(gene)]; ag <- unique(ag, by = "gene")
# Nominal thresholds of the original submission: p < 0.01 in the three sources, |log2FC| > 1 in the RNA-seq contrasts
nomsig <- function(f) { x <- as.data.table(readRDS(file.path(B, f))); x[, Symbol := as.character(Symbol)]; unique(toupper(x[!is.na(pvalue) & pvalue < 0.01 & !is.na(log2FoldChange) & abs(log2FoldChange) > 1 & !is.na(Symbol) & nzchar(Symbol)]$Symbol)) }
nominal <- Reduce(intersect, list(nomsig("0_DGE_GTEx/DE_full_OVARY_DESeq2_GTEx.rds"), nomsig("1_DGE_AE/DE_full_OVARY_DESeq2_AE.rds"), toupper(rra[!is.na(p_raw) & p_raw < 0.01]$gene)))
votos <- unique(ag[, .(gene, GTEx, AE)]); cons0 <- ag[n_sources == 3]$gene
mra <- read_tsv(file.path(B, "5_MRA/core_mra.tsv"), show_col_types = FALSE); sigr <- mra %>% filter(padj_emp <= 0.05) %>% arrange(desc(abs(NES)))
regs <- readRDS(file.path(B, "5_MRA/cancer_ovary_regulon_300bt_p1e-8.rds"))[sigr$TF]; targets <- lapply(regs, function(x) toupper(names(x$tfmode)))
cache <- readRDS(file.path(B, "7_Figures/7_2_depmap_ovary_24Q4_646_cache.rds"))
med_all <- cache$crispr %>% group_by(gene) %>% summarise(med = median(dep, na.rm = TRUE), .groups = "drop"); med <- setNames(med_all$med, toupper(med_all$gene)); tpm <- cache$expr_tpm
prior <- function(cons) { cons <- cons[!is.na(med[cons])]; univ <- intersect(cons, unique(unlist(targets))); hd <- univ[med[univ] <= -1]
  tg <- lapply(targets, intersect, univ); M <- lengths(tg); k <- vapply(tg, function(v) sum(v %in% hd), 0L)
  p <- phyper(k - 1, M, length(univ) - M, length(hd), lower.tail = FALSE); padj <- p.adjust(p, "BH")
  enr <- names(tg)[names(tg) %in% sigr$TF[1:227] & padj < 0.01 & k >= 10]
  cand <- enr[!is.na(med[enr]) & med[enr] <= -0.5 & !is.na(tpm[enr]) & tpm[enr] >= 1]; list(univ = univ, hd = hd, enr = enr, cand = sort(cand)) }
b <- prior(cons0); cat("\nReference: consensus", length(cons0), "| with DepMap data and in the network", length(b$univ), "| HD-genes", length(b$hd), "| enriched", length(b$enr), "| candidates", length(b$cand), "\n")
dir3 <- function(geo_dir) merge(votos[!is.na(GTEx) & !is.na(AE)], geo_dir, by = "gene")
nG <- nrow(rr)
variantes <- list(
  "Reference: BH-adjusted p < 0.05 in the three sources" = cons0,
  "Nominal p < 0.01 in the three sources (thresholds of the original submission, applied to the corrected data)" = nominal,
  "Reference, restricted to genes with the same direction in the three sources" = ag[n_sources == 3 & GTEx == AE & AE == GEO]$gene,
  "Reference, without genes that change in the opposite direction in two or more GEO series" = intersect(cons0, x[contra < 2]$gene),
  "GEO by weighted Stouffer combination of signed z-scores, same number of genes as the reference" = dir3(m[order(-abs(Z))][1:nG, .(gene, GEO = ifelse(Z > 0, "up", "down"))])$gene,
  "GEO by random-effects meta-analysis of log fold changes, same number of genes as the reference" = dir3(m[order(-abs(Zr))][1:nG, .(gene, GEO = ifelse(Zr > 0, "up", "down"))])$gene,
  "GEO by weighted Stouffer combination, BH-adjusted p < 0.05" = dir3(m[padj < 0.05, .(gene, GEO = ifelse(Z > 0, "up", "down"))])$gene,
  "GEO by random-effects meta-analysis, BH-adjusted p < 0.05" = dir3(m[padj_r < 0.05, .(gene, GEO = ifelse(Zr > 0, "up", "down"))])$gene)
res <- rbindlist(lapply(names(variantes), function(nm) { cs <- unique(variantes[[nm]]); r <- prior(cs)
  data.table(variant = nm, consensus_genes = length(cs), in_reference_consensus = sum(cs %in% cons0), HD_genes = length(r$hd), HD_in_reference = sum(r$hd %in% b$hd), enriched_regulators = length(r$enr), enriched_in_reference = sum(r$enr %in% b$enr),
             candidates = length(r$cand), kept_of_reference = sum(r$cand %in% b$cand), lost = paste(setdiff(b$cand, r$cand), collapse = ","), gained = paste(setdiff(r$cand, b$cand), collapse = ",")) }))
options(width = 250); print(res[, -1]); fwrite(res, file.path(OUT_DIR, "signature_definition_sensitivity.tsv"), sep = "\t"); fwrite(m, file.path(OUT_DIR, "geo_signed_meta_analysis_genes.tsv"), sep = "\t")
