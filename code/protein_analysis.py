import sys, json, numpy as np, pandas as pd, warnings
warnings.filterwarnings("ignore")
from scipy import stats
import statsmodels.api as sm, gseapy as gp
D = sys.argv[1]
q = json.load(open(D + "/pdc/PDC000125_log2_ratio.json"))["data"]["quantDataMatrix"]
P = pd.DataFrame(q[1:], columns=q[0]).set_index("Gene/Aliquot").apply(pd.to_numeric, errors="coerce"); P.columns = [c.split(":")[-1] for c in P.columns]
mp = json.load(open(D + "/pdc/pdc_case_sample_aliquot.json"))["data"]["paginatedCasesSamplesAliquots"]["casesSamplesAliquots"]
al = {a["aliquot_submitter_id"]: (r["case_submitter_id"], s["sample_type"]) for r in mp for s in r["samples"] for a in s["aliquots"]}
info = pd.DataFrame([(c, *al.get(c, (None, None))) for c in P.columns], columns=["aliquot", "case", "stype"]).set_index("aliquot")
print("protein matrix:", P.shape, "| mapped aliquots:", info.case.notna().sum(), "| sample types:", info.stype.value_counts().to_dict())
T = P.loc[:, info.index[info.stype == "Primary Tumor"]]; T.columns = info.loc[T.columns, "case"]; T = T.T.groupby(level=0).mean().T    # average duplicate tumour aliquots
N = P.loc[:, info.index[info.stype == "Solid Tissue Normal"]]; N.columns = info.loc[N.columns, "case"]; N = N.T.groupby(level=0).mean().T
cl = pd.read_csv(D + "/cptac_subtype_estimates.csv", index_col=0); M = pd.read_csv(D + "/cptac_meta.csv", index_col=0)
cases = [c for c in T.columns if c in cl.index and c in M.index]; print("tumour cases with grade/subtype:", len(cases))
meta = M.loc[cases, ["group", "grade", "sub4", "stage_grp"]].copy(); meta["g3"] = (meta.group == "high").astype(float); meta["adv"] = (meta.stage_grp == "II-IV").astype(float).where(meta.stage_grp.notna())
Tt = T[cases]; print("detected proteins among key genes:", {g: (g in Tt.index) for g in ["DHRS2", "ESR1", "PGR", "MKI67", "TOP2A", "CCNB1", "BIRC5", "CCNE1", "AR", "MUC1", "TBC1D31", "RBP4", "STAT1", "CD274", "PCNA", "MCM2", "L1CAM", "TP53"]})
# RNA for same cases
C = pd.read_csv(D + "/cptac_counts.csv", index_col=0); cn = pd.read_csv(D + "/cptac_gene_names.csv", index_col=0).gene_name; cpm = np.log2(C.div(C.sum(), axis=1) * 1e6 + 1)
cpm["sym"] = cn.reindex(cpm.index).values; cpm = cpm.dropna(subset=["sym"]); cpm["_m"] = cpm.drop(columns="sym").mean(axis=1); cpm = cpm.sort_values("_m", ascending=False).drop_duplicates("sym").set_index("sym").drop(columns="_m")
print("\n=== Protein vs RNA correlation (Spearman, tumours with both) ===")
for g in ["DHRS2", "ESR1", "PGR", "MKI67", "TOP2A", "CCNB1", "BIRC5", "AR", "MUC1", "TBC1D31", "STAT1"]:
    if g in Tt.index and g in cpm.index:
        x = pd.concat([Tt.loc[g], cpm.loc[g, [c for c in cases if c in cpm.columns]]], axis=1, keys=["prot", "rna"]).dropna(); print(f"  {g}: rho={stats.spearmanr(x.prot, x.rna)[0]:+.2f} (n={len(x)})")
# scores
Hh = gp.get_library("MSigDB_Hallmark_2020", organism="Human"); Z = Tt.sub(Tt.mean(axis=1), axis=0).div(Tt.std(axis=1), axis=0)
def sc(gl): g = [x for x in set(gl) if x in Z.index]; return Z.loc[g].mean(), len(g)
S = pd.DataFrame(index=cases); S["prolif_protein"], n1 = sc(Hh["E2F Targets"] + Hh["G2-M Checkpoint"]); S["ER_early_protein"], n2 = sc(Hh["Estrogen Response Early"]); print(f"\nHallmark proteins detected: E2F+G2M {n1} genes, ER early {n2} genes")
for g in ["DHRS2", "ESR1", "PGR", "MKI67", "TOP2A", "CCNB1", "BIRC5", "AR", "MUC1", "TBC1D31", "RBP4", "STAT1", "CD274", "L1CAM"]:
    if g in Z.index: S[g] = Z.loc[g]
S = S.join(meta)
def fit(d, y, cov):
    x = d[[y, "g3"] + cov].dropna(); ys = (x[y] - x[y].mean()) / x[y].std(); r = sm.OLS(ys, sm.add_constant(x[["g3"] + cov].astype(float))).fit(); ci = r.conf_int().loc["g3"]; return r.params["g3"], ci[0], ci[1], r.pvalues["g3"], len(x), int(x.g3.sum())
A = S[S.sub4.isin(["NSMP", "hyper", "amb"])].copy()
for df in (S, A): df["sub_hyper"] = (df.sub4 == "hyper").astype(float); df["sub_amb"] = (df.sub4 == "amb").astype(float); df["sub_CNH"] = (df.sub4 == "CNH").astype(float)
print("\n=== Protein abundance: G3 vs G1/G2 (effect in SD units; 95% CI; p) ===")
print(f"{'protein':18s} {'non-CN-high: grade only':34s} {'non-CN-high: +stage+subtype':34s} {'all endometrioid: +stage+subtype':34s}")
outs = [c for c in S.columns if c in ["prolif_protein", "ER_early_protein", "DHRS2", "ESR1", "PGR", "MKI67", "TOP2A", "CCNB1", "BIRC5", "AR", "MUC1", "TBC1D31", "RBP4", "STAT1", "CD274", "L1CAM"]]
for y in outs:
    a = fit(A, y, []); b = fit(A, y, ["adv", "sub_hyper", "sub_amb"]); c = fit(S, y, ["adv", "sub_hyper", "sub_amb", "sub_CNH"]); f = lambda t: f"{t[0]:+.2f} ({t[1]:+.2f},{t[2]:+.2f}) p={t[3]:.2g}"
    print(f"{y:18s} {f(a):34s} {f(b):34s} {f(c):34s}")
print(f"\nn: non-CN-high {a[4]} (G3 {a[5]}); all endometrioid {c[4]} (G3 {c[5]})")
# tumour vs normal
print("\n=== Tumour vs normal (paired where both present; Wilcoxon) ===")
pairs = [c for c in T.columns if c in N.columns]; print("paired cases:", len(pairs))
for g in ["DHRS2", "ESR1", "PGR", "MKI67", "TOP2A", "AR", "MUC1"]:
    if g in T.index and g in N.index:
        x = pd.concat([T.loc[g, pairs], N.loc[g, pairs]], axis=1, keys=["T", "N"]).dropna(); print(f"  {g}: median log2 ratio tumour {x['T'].median():+.2f} vs normal {x['N'].median():+.2f} (n={len(x)}, p={stats.wilcoxon(x['T'], x['N']).pvalue:.2g})")
S.to_csv(D + "/pdc/protein_scores_by_case.csv")
