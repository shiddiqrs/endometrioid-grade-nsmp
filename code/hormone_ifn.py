import sys, numpy as np, pandas as pd, warnings
warnings.filterwarnings("ignore")
import statsmodels.api as sm, gseapy as gp
from statsmodels.stats.multitest import multipletests
D = sys.argv[1]
H = gp.get_library("MSigDB_Hallmark_2020", organism="Human")
SETS = {"ER_early": H["Estrogen Response Early"], "ER_late": H["Estrogen Response Late"], "IFNg": H["Interferon Gamma Response"], "IFNa": H["Interferon Alpha Response"],
        "immune_cyto": ["PTPRC", "CD3E", "CD8A", "GZMB", "PRF1", "CXCL9", "CXCL10", "PDCD1", "CD274"]}
GENES = ["ESR1", "PGR", "CD274"]
STROMA = ["COL1A1", "COL1A2", "COL3A1", "COL5A1", "COL6A1", "DCN", "LUM", "FBLN1", "PDGFRB", "FAP", "THY1", "SPARC", "ACTA2", "TAGLN", "MYH11", "DES", "CNN1", "PECAM1", "VWF", "CDH5", "CLDN5", "KDR", "ENG"]
def collapse(X, sym):
    X = X.copy(); X["sym"] = sym.reindex(X.index).values; X = X.dropna(subset=["sym"]); X["_m"] = X.drop(columns="sym").mean(axis=1)
    return X.sort_values("_m", ascending=False).drop_duplicates("sym").set_index("sym").drop(columns="_m")
def zs(X): X = X[X.var(axis=1) > 0]; return X.sub(X.mean(axis=1), axis=0).div(X.std(axis=1), axis=0)
def build(Z):
    S = pd.DataFrame({k: Z.loc[[g for g in set(v) if g in Z.index]].mean() for k, v in SETS.items()}); S["stroma"] = Z.loc[[g for g in STROMA if g in Z.index]].mean()
    for g in GENES: S[g] = Z.loc[g]
    return S
def fit(d, y, cols, lab=None):
    x = d[[y] + cols].dropna(); xs = (x[y] - x[y].mean()) / x[y].std(); r = sm.OLS(xs, sm.add_constant(x[cols].astype(float))).fit(); ci = r.conf_int().loc["g3"]
    return r.params["g3"], ci[0], ci[1], r.pvalues["g3"], len(x)
OUT = ["ER_early", "ER_late", "ESR1", "PGR", "IFNg", "IFNa", "immune_cyto", "CD274"]
cohorts = {}
# TCGA
names = pd.read_csv(D + "/gene_names.csv", index_col=0).gene_name
L = zs(collapse(pd.read_csv(D + "/log2_norm_final_stage.csv", index_col=0), names)); meta = pd.read_csv(D + "/meta_used.csv", index_col=0).loc[L.columns]; clin = pd.read_csv(D + "/clinical.csv", index_col=0)
T = build(L); T["g3"] = (meta.group == "high").astype(float); T["adv"] = (pd.read_csv(D + "/stage_gdc.csv", index_col=0)["stage3"].reindex(T.index) == "II-IV").astype(float)
T["logTMB"] = np.log2(pd.to_numeric(clin.loc[T.index, "TMB_NONSYNONYMOUS"], errors="coerce") + 1); T["FGA"] = pd.to_numeric(clin.loc[T.index, "FRACTION_GENOME_ALTERED"], errors="coerce"); T["MSI"] = pd.to_numeric(clin.loc[T.index, "MSI_SENSOR_SCORE"], errors="coerce")
cohorts["TCGA CN-low endometrioid"] = (T, ["adv"], ["adv", "stroma"], ["adv", "stroma", "logTMB", "FGA", "MSI"])
# CPTAC
C = pd.read_csv(D + "/cptac_counts.csv", index_col=0); cn = pd.read_csv(D + "/cptac_gene_names.csv", index_col=0).gene_name; M = pd.read_csv(D + "/cptac_meta.csv", index_col=0); sub = pd.read_csv(D + "/cptac_subtype_estimates.csv", index_col=0)
cpm = np.log2(C.div(C.sum(), axis=1) * 1e6 + 1); A = M[M.sub4.isin(["NSMP", "hyper", "amb"])]
P = build(zs(collapse(cpm[A.index], cn))); P["g3"] = (A.group == "high").astype(float); P["adv"] = (A.stage_grp == "II-IV").astype(float).where(A.stage_grp.notna()); P["sub_hyper"] = (A.sub4 == "hyper").astype(float); P["sub_amb"] = (A.sub4 == "amb").astype(float)
P["logTMB"] = np.log2(sub.TMB.reindex(P.index) + 1); P["FGA"] = sub.FGA.reindex(P.index)
cohorts["CPTAC-3 non-CN-high"] = (P, ["adv", "sub_hyper", "sub_amb"], ["adv", "sub_hyper", "sub_amb", "stroma"], ["adv", "sub_hyper", "sub_amb", "stroma", "logTMB", "FGA"])
# GSE17025
V = pd.read_csv(D + "/validation_expr.csv", index_col=0); vm = pd.read_csv(D + "/validation_meta.csv", index_col=0); G = build(zs(V[vm.index])); G["g3"] = (vm.group == "high").astype(float); cohorts["GSE17025 stage I"] = (G, [], ["stroma"], None)
print("Effect of G3 vs G1/G2 on each score, in SD units of the score (95% CI); p\n")
for cname, (d, c2, c3, c4) in cohorts.items():
    print(f"=== {cname}: n={len(d)} (G3 {int(d.g3.sum())}) ===")
    rows = []
    for y in OUT:
        r = {"outcome": y}
        for lab, cols in [("grade", []), ("+stage/subtype", c2), ("+stroma", c3)] + ([("+TMB/FGA", c4)] if c4 else []):
            b, lo, hi, p, n = fit(d, y, ["g3"] + cols); r[lab] = f"{b:+.2f} ({lo:+.2f},{hi:+.2f}) p={p:.2g}"; r["p_" + lab] = p
        rows.append(r)
    R = pd.DataFrame(rows).set_index("outcome"); R["FDR(+stage/subtype)"] = multipletests(R["p_+stage/subtype"], method="fdr_bh")[1]
    cols_show = [c for c in R.columns if not c.startswith("p_")]; print(R[cols_show].round(3).to_string(), "\n")
# CPTAC strata (all endometrioid, z-scored within the whole cohort)
Mall = M.copy(); Pall = build(zs(collapse(cpm[Mall.index], cn))); Pall["g3"] = (Mall.group == "high").astype(float); Pall["adv"] = (Mall.stage_grp == "II-IV").astype(float).where(Mall.stage_grp.notna()); Pall["sub4"] = Mall.sub4
print("=== CPTAC-3 within estimated subtype (adjusted for stage; z-scored within whole endometrioid cohort) ===")
for sb in ["hyper", "CNH", "NSMP"]:
    d = Pall[Pall.sub4 == sb]; ng = int(d.g3.sum()); line = f"{sb} (n={len(d)}, G3 {ng}): "
    if ng < 3: print(line + "too few G3"); continue
    parts = []
    for y in ["ER_early", "ESR1", "PGR", "IFNg", "IFNa", "immune_cyto"]:
        b, lo, hi, p, n = fit(d, y, ["g3", "adv"]); parts.append(f"{y} {b:+.2f} (p={p:.2g})")
    print(line + "; ".join(parts))
print("\nMedian score by estimated subtype (CPTAC-3, whole cohort, z units): ")
print(Pall.groupby("sub4")[["ER_early", "ESR1", "PGR", "IFNg", "immune_cyto"]].median().round(2).to_string())
