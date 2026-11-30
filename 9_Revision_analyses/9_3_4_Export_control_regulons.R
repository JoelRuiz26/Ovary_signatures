#!/usr/bin/env Rscript

# ============================================================
# Regulons and expected gene sets of the positive controls of the
# Perturb-seq analysis.
#
# Ten transcription factors with a well-characterized target program,
# each paired in advance with the MSigDB Hallmark gene set expected to
# decrease after its silencing. Exports their ARACNe-AP regulons from the
# TCGA-OV network and the Hallmark gene sets.
#
# Input:  5_MRA/cancer_ovary_regulon_300bt_p1e-8.rds, msigdbr
# Output (9_Revision_analyses/perturbseq/):
#         control_regulons.tsv, control_hallmark_sets.tsv, control_pairs.tsv
# ============================================================

suppressPackageStartupMessages(library(data.table))

BASE    <- Sys.getenv("OVARY_SIGNATURES", "~/Ovary_signatures")  # project data root
OUT_DIR <- file.path(BASE, "9_Revision_analyses/perturbseq")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

reg <- readRDS(file.path(BASE, "5_MRA/cancer_ovary_regulon_300bt_p1e-8.rds"))

# control -> Hallmark gene set expected to decrease when it is silenced
ctl <- c(E2F1 = "HALLMARK_E2F_TARGETS", TFDP1 = "HALLMARK_E2F_TARGETS",
         MYC = "HALLMARK_MYC_TARGETS_V1", MAX = "HALLMARK_MYC_TARGETS_V1",
         FOXM1 = "HALLMARK_G2M_CHECKPOINT", MYBL2 = "HALLMARK_G2M_CHECKPOINT", LIN54 = "HALLMARK_G2M_CHECKPOINT",
         SREBF2 = "HALLMARK_CHOLESTEROL_HOMEOSTASIS", GATA1 = "HALLMARK_HEME_METABOLISM", TP53 = "HALLMARK_P53_PATHWAY")

r <- rbindlist(lapply(names(ctl), function(g) data.table(
  driver = g, target = names(reg[[g]]$tfmode), tfmode = reg[[g]]$tfmode, likelihood = reg[[g]]$likelihood)))
fwrite(r, file.path(OUT_DIR, "control_regulons.tsv"), sep = "\t")
print(r[, .(n = .N, pos = sum(tfmode > 0)), by = driver])

h <- as.data.table(msigdbr::msigdbr(species = "Homo sapiens", collection = "H"))[gs_name %in% ctl, .(gs_name, gene_symbol)]
fwrite(unique(h), file.path(OUT_DIR, "control_hallmark_sets.tsv"), sep = "\t")
print(h[, .N, by = gs_name])
fwrite(data.table(driver = names(ctl), hallmark = ctl), file.path(OUT_DIR, "control_pairs.tsv"), sep = "\t")
