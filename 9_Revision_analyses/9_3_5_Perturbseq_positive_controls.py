#!/usr/bin/env python
"""Positive controls of the Perturb-seq analysis (same test as
9_3_2_Perturbseq_regulon_response.py).

For ten transcription factors with a well-characterized target program: do their
targets go down when they are silenced, on the raw z-score and on the residual after
removing the shared response? Two gene sets per control: the expected MSigDB Hallmark
set (sensitivity of the assay) and its ARACNe-AP regulon from TCGA-OV (whether a regulon
inferred as those of the candidates captures the response). A control counts as detected
when its gene set decreases both before and after the removal of the shared response.

Input:  9_Revision_analyses/perturbseq/control_pairs.tsv, control_hallmark_sets.tsv,
        control_regulons.tsv (9_3_4_Export_control_regulons.R), enriched_regulons.tsv
        (9_3_1_Export_regulons.R); <dataset>_normalized_bulk_01.h5ad in REPLOGLE_DIR
        (default $OVARY_SIGNATURES/data/replogle2022)
Output: 9_Revision_analyses/perturbseq/perturbseq_positive_controls.tsv
Usage:  python 9_3_5_Perturbseq_positive_controls.py [dataset ...]
        (default: K562_essential K562_gwps rpe1)
"""
import os, sys, numpy as np, pandas as pd, anndata as ad
from scipy.stats import mannwhitneyu, false_discovery_control

BASE = os.path.expanduser(os.environ.get("OVARY_SIGNATURES", "~/Ovary_signatures"))  # project data root
DATA = os.environ.get("REPLOGLE_DIR", os.path.join(BASE, "data/replogle2022"))
OUT_DIR = os.path.join(BASE, "9_Revision_analyses/perturbseq")
datasets = sys.argv[1:] or ["K562_essential", "K562_gwps", "rpe1"]
pares = pd.read_csv(os.path.join(OUT_DIR, "control_pairs.tsv"), sep="\t")
hm = pd.read_csv(os.path.join(OUT_DIR, "control_hallmark_sets.tsv"), sep="\t").groupby("gs_name").gene_symbol.apply(set).to_dict()
rc = pd.read_csv(os.path.join(OUT_DIR, "control_regulons.tsv"), sep="\t")
cand = pd.read_csv(os.path.join(OUT_DIR, "enriched_regulons.tsv"), sep="\t"); cand = cand[cand.candidate]
reg_pos = {d: set(g[g.tfmode > 0].target) for d, g in pd.concat([rc, cand]).groupby("driver")}
reg_all = {d: set(g.target) for d, g in pd.concat([rc, cand]).groupby("driver")}

def mw(x, y):
    return mannwhitneyu(x, y, alternative="less").pvalue if len(x) > 2 else np.nan

rows = []
for ds in datasets:
    a = ad.read_h5ad(os.path.join(DATA, f"{ds}_normalized_bulk_01.h5ad"))
    X = pd.DataFrame(np.asarray(a.X), index=a.obs_names, columns=a.var["gene_name"].values)
    X = X.loc[:, ~X.columns.duplicated()].replace([np.inf, -np.inf], np.nan)
    X = X.loc[:, X.notna().all(axis=0)].astype("float64")
    pert_gene = a.obs_names.str.split("_").str[1]
    generic = X.mean(axis=0); g0 = generic - generic.mean()
    for _, r in pares.iterrows():
        d = r.driver; idx = np.where(pert_gene == d)[0]
        if len(idx) == 0:
            rows.append(dict(dataset=ds, driver=d, in_screen=False)); continue
        o = a.obs.iloc[idx[0]]; z = X.iloc[idx[0]]
        beta = np.dot(z - z.mean(), g0) / np.dot(g0, g0); zr = z - beta * generic
        for tipo, pos_set, excl in [("hallmark", hm[r.hallmark], hm[r.hallmark]), ("regulon", reg_pos[d], reg_all[d])]:
            pos = z.index.isin(pos_set - {d}); bg = ~z.index.isin(excl | {d})
            # rank of the control's own gene set among the regulons of the candidates and of the controls
            med = {k: zr[zr.index.isin(v - {k})].median() for k, v in reg_pos.items() if k != d}
            own = zr[pos].median()
            rows.append(dict(dataset=ds, driver=d, in_screen=True, set_type=tipo, set_name=r.hallmark if tipo == "hallmark" else "ARACNe regulon",
                             n_cells=int(o.num_cells_filtered), kd_fold_expr=round(float(o.fold_expr), 3),
                             cor_with_generic=round(float(np.corrcoef(z, generic)[0, 1]), 3), beta_generic=round(float(beta), 3),
                             n_pos_measured=int(pos.sum()), med_z_pos=round(z[pos].median(), 3), med_z_bg=round(z[bg].median(), 3), p_down=mw(z[pos], z[bg]),
                             med_zres_pos=round(own, 3), med_zres_bg=round(zr[bg].median(), 3), p_down_resid=mw(zr[pos], zr[bg]),
                             med_generic_pos=round(generic[pos].median(), 3), med_generic_bg=round(generic[bg].median(), 3),
                             own_rank=1 + sum(v < own for v in med.values()), n_sets=len(med) + 1))
res = pd.DataFrame(rows)
for c in ["p_down", "p_down_resid"]:  # BH within each screen and type of gene set
    m = res[c].notna()
    res.loc[m, c + "_BH"] = res[m].groupby(["dataset", "set_type"])[c].transform(lambda p: false_discovery_control(p.values))
res.to_csv(os.path.join(OUT_DIR, "perturbseq_positive_controls.tsv"), sep="\t", index=False)
pd.set_option("display.width", 260); pd.set_option("display.max_columns", 30); pd.set_option("display.max_rows", 200)
t = res[res.in_screen == True].sort_values(["set_type", "dataset", "driver"])
print(t[["dataset", "driver", "set_type", "n_cells", "kd_fold_expr", "cor_with_generic", "n_pos_measured", "med_z_pos", "med_z_bg", "p_down_BH",
         "med_zres_pos", "med_zres_bg", "p_down_resid_BH", "med_generic_pos", "med_generic_bg", "own_rank", "n_sets"]].to_string(index=False))
print("\nBy screen and gene-set type: controls in the screen | p_down_BH < 0.05 | p_down_resid_BH < 0.05 | decrease before and after | own set in the top third")
for (ds, tp), g in t.groupby(["dataset", "set_type"]):
    print(ds, tp, len(g), (g.p_down_BH < 0.05).sum(), (g.p_down_resid_BH < 0.05).sum(), ((g.p_down_BH < 0.05) & (g.p_down_resid_BH < 0.05)).sum(), (g.own_rank <= g.n_sets / 3).sum())
print("not in the screen:", res[res.in_screen == False].groupby("dataset").driver.apply(lambda s: ", ".join(s)).to_dict())
