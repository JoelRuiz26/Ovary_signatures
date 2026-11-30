#!/usr/bin/env Rscript

# ============================================================
# Figure of the Fano factor by gene subset (Supplementary Figure S3).
#
# Violin plots of the Fano factor of the genes of each subset (not
# differentially expressed, one source, one RNA-seq contrast and GEO,
# both RNA-seq contrasts only, consensus), in the TCGA-GTEx and TCGA-AE
# data, before and after adjustment for mean expression, with the tests
# of 9_1_1_Fano_tests.R (consensus against the genes of both RNA-seq
# contrasts only and against the genes of one source) in the panels.
#
# Input:  3_Consensus_DGE_analysis/3_3_Fano_Factor/3_3_3_fano_{GTEX,AE}_raw.rds,
#         3_Consensus_DGE_analysis/3_1_Core_signature/3_0_2_allgenes.tsv
# Output (9_Revision_analyses/consensus/):
#         Figure_S_fano.pdf / .png, fano_tests_figure.tsv
# ============================================================

suppressMessages({library(dplyr); library(readr); library(splines); library(ggplot2); library(patchwork)})
invisible(Sys.setlocale("LC_CTYPE", "C.UTF-8"))
FONT <- Sys.getenv("FIGURE_FONT", "sans")  # e.g. Arimo, if installed
cliff <- function(x, y) 2 * unname(wilcox.test(x, y)$statistic) / (length(x) * length(y)) - 1
BASE    <- Sys.getenv("OVARY_SIGNATURES", "~/Ovary_signatures")  # project data root
OUT_DIR <- file.path(BASE, "9_Revision_analyses/consensus")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
B <- file.path(BASE, "3_Consensus_DGE_analysis")
fa <- list(`TCGA-GTEx data` = readRDS(file.path(B, "3_3_Fano_Factor/3_3_3_fano_GTEX_raw.rds")), `TCGA-AE data` = readRDS(file.path(B, "3_3_Fano_Factor/3_3_3_fano_AE_raw.rds")))
all <- read_tsv(file.path(B, "3_1_Core_signature/3_0_2_allgenes.tsv"), show_col_types = FALSE) %>% filter(!is.na(ensembl)) %>% distinct(ensembl, .keep_all = TRUE) %>%
  mutate(subset = case_when(n_sources == 3 ~ "consensus", gtex == 1 & ae == 1 ~ "rnaseq", (ae == 1 | gtex == 1) & geo == 1 ~ "rnaseq_geo", TRUE ~ "one"))
niv <- c(not_DE = "Not\ndifferentially\nexpressed", one = "One\nsource\n", rnaseq_geo = "One RNA-seq\ncontrast\nand GEO", rnaseq = "Both RNA-seq\ncontrasts\nonly", consensus = "Consensus\n(three\nsources)")
d <- bind_rows(lapply(names(fa), function(co) { x <- fa[[co]] %>% left_join(all %>% select(gene = ensembl, subset), by = "gene") %>%
  mutate(subset = coalesce(subset, "not_DE"), lf = log10(fano_factor + 1), lm_ = log10(mean_expression + 1)); x$res <- residuals(lm(lf ~ ns(lm_, 5), data = x)); x$cohort <- co; x }))
d$subset <- factor(d$subset, levels = names(niv)); d$cohort <- factor(d$cohort, levels = names(fa))
# Consensus genes against the two reference groups (two-sided Wilcoxon test and Cliff's delta)
pr <- bind_rows(lapply(names(fa), function(co) bind_rows(lapply(c("rnaseq", "one"), function(ref) bind_rows(lapply(c("lf", "res"), function(v) {
  x <- d[[v]][d$cohort == co & d$subset == "consensus"]; y <- d[[v]][d$cohort == co & d$subset == ref]
  tibble(cohort = co, ref = ref, var = v, p = wilcox.test(x, y)$p.value, delta = cliff(x, y)) }))))))
print(as.data.frame(pr), digits = 3); print(d %>% count(cohort, subset))
sup <- function(e) chartr("-0123456789", "\u207b\u2070\u00b9\u00b2\u00b3\u2074\u2075\u2076\u2077\u2078\u2079", as.character(e))
fp <- function(p) if (p < 0.001) { e <- floor(log10(p)); sprintf("p = %.1f \u00d7 10%s", p / 10^e, sup(e)) } else sprintf("p = %.2g", p)
col <- c(not_DE = "grey80", one = "grey60", rnaseq_geo = "#9ecae1", rnaseq = "#6baed6", consensus = "#de2d26")
panel <- function(co, v, ylab, tag) { x <- d[d$cohort == co, ]; n <- table(x$subset); rg <- range(x[[v]]); h <- diff(rg)
  an <- pr[pr$cohort == co & pr$var == v, ] %>% mutate(x0 = ifelse(ref == "rnaseq", 4, 2), y = rg[2] + ifelse(ref == "rnaseq", 0.07, 0.19) * h,
    lab = sprintf("%s; Cliff\u2019s \u03b4 = %.2f", vapply(p, fp, ""), delta))
  ggplot(x, aes(subset, .data[[v]], fill = subset)) + geom_violin(linewidth = 0.25, scale = "width", width = 0.85) + geom_boxplot(width = 0.14, outlier.shape = NA, linewidth = 0.25, fill = "white") +
    geom_segment(data = an, aes(x = x0, xend = 5, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.3) +
    geom_text(data = an, aes(x = (x0 + 5) / 2, y = y + 0.035 * h, label = lab), inherit.aes = FALSE, size = 2.3, family = FONT) +
    scale_fill_manual(values = col, guide = "none") + scale_x_discrete(labels = paste0(niv, "\nn = ", trimws(format(as.integer(n[names(niv)]), big.mark = ",")))) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.06))) + labs(x = NULL, y = ylab, title = co, tag = tag) +
    theme_classic(base_size = 8, base_family = FONT) + theme(plot.title = element_text(size = 8.5, face = "bold", hjust = 0.5), plot.tag = element_text(face = "bold", size = 10), axis.text.x = element_text(size = 6.2, lineheight = 0.9)) }
yl1 <- expression(log[10]~"(Fano factor + 1)"); yl2 <- "Fano factor adjusted for mean expression\n(residual of the spline fit)"
p <- (panel(names(fa)[1], "lf", yl1, "A") | panel(names(fa)[2], "lf", yl1, "B")) / (panel(names(fa)[1], "res", yl2, "C") | panel(names(fa)[2], "res", yl2, "D"))
ggsave(file.path(OUT_DIR, "Figure_S_fano.pdf"), p, width = 8.4, height = 7, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "Figure_S_fano.png"), p, width = 8.4, height = 7, dpi = 200)
write_tsv(pr, file.path(OUT_DIR, "fano_tests_figure.tsv"))
