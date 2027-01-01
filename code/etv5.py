import sys, json, gzip, numpy as np, pandas as pd, warnings
warnings.filterwarnings("ignore")
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scipy import stats
import statsmodels.api as sm
from sklearn.metrics import roc_auc_score
from cohorts_common import load, collapse, zs
D = sys.argv[1]; co = dict(load(D))
# expO
h = json.load(open(D + "/geo2/expo_header.json")); sel = set(json.load(open(D + "/geo2/expo_endometrioid_gsm.json"))); acc = h["acc"]; f = h["fields"]
with gzip.open(D + "/geo2/GSE2109_series_matrix.txt.gz", "rt", encoding="utf-8", errors="ignore") as fh:
    for line in fh:
        if line.startswith("!series_matrix_table_begin"): break
    X = pd.read_csv(fh, sep="\t", index_col=0, usecols=lambda c: c == "ID_REF" or c.strip('"') in sel)
X.columns = [c.strip('"') for c in X.columns]; X.index = [str(i).strip('"') for i in X.index]; X = X[~X.index.str.startswith("!")].apply(pd.to_numeric, errors="coerce")
ann = pd.read_csv(D + "/geo/GPL570.annot.gz", sep="\t", skiprows=27, usecols=["ID", "Gene symbol"], dtype=str, low_memory=False).dropna(subset=["Gene symbol"]); ann = ann[~ann["Gene symbol"].str.contains("///")].set_index("ID")["Gene symbol"]
X = X[X.index.isin(ann.index)]; X = np.log2(X.clip(lower=1)) if np.nanmax(X.values) > 100 else X; Zx = zs(collapse(X, ann))
meta = pd.DataFrame({"grade": pd.to_numeric([f["Pathological Grade"][acc.index(a)] for a in X.columns], errors="coerce"), "stage": [f["Pathological Stage"][acc.index(a)] for a in X.columns]}, index=X.columns); meta = meta[meta.grade.isin([1, 2, 3])]
Sx = pd.DataFrame(index=meta.index); Sx["g3"] = (meta.grade == 3).astype(float); Sx["grade"] = meta.grade; Sx["adv"] = meta.stage.str[0].map({"1": 0.0, "2": 1.0, "3": 1.0, "4": 1.0}); co["expO endometrioid"] = (Sx, [], Zx[meta.index])
def fit(y, d, cov):
    x = pd.concat([y.rename("y"), d[["g3"] + cov]], axis=1).dropna(); ys = (x.y - x.y.mean()) / x.y.std(); r = sm.OLS(ys, sm.add_constant(x[["g3"] + cov].astype(float))).fit(); ci = r.conf_int().loc["g3"]; return r.params["g3"], ci[0], ci[1], r.pvalues["g3"], len(x), r
print("ETV5 and DHRS2 in each cohort\n")
for cname, (S, subs, Z) in co.items():
    if "ETV5" not in Z.index or "DHRS2" not in Z.index: print(cname, ": ETV5 or DHRS2 not measured after filtering"); continue
    d = S[["g3"] + [c for c in ["adv"] + subs if c in S.columns]].copy(); cov = [c for c in d.columns if c != "g3" and d[c].notna().any()]
    e, dh = Z.loc["ETV5", d.index], Z.loc["DHRS2", d.index]; pg = Z.loc["PGR", d.index] if "PGR" in Z.index else None
    b, lo, hi, p, n, _ = fit(e, d, cov); a = roc_auc_score(d.g3, e)
    print(f"=== {cname}: n={n} (G3 {int(d.g3.sum())}) | covariates {cov or 'none'}")
    print(f"  ETV5 G3 vs G1/2: {b:+.2f} SD ({lo:+.2f},{hi:+.2f}), p={p:.2g}; AUC {a:.2f}")
    rho = stats.spearmanr(e, dh); res = lambda s: s - s.groupby(d.g3).transform("mean"); rho_adj = stats.spearmanr(res(e), res(dh))
    print(f"  Spearman(ETV5, DHRS2): raw rho={rho[0]:+.2f} (p={rho[1]:.2g}); within-grade-group rho={rho_adj[0]:+.2f} (p={rho_adj[1]:.2g})")
    if pg is not None: r2 = stats.spearmanr(res(e), res(pg)); print(f"  within-grade-group rho(ETV5, PGR)={r2[0]:+.2f} (p={r2[1]:.2g})")
    b0 = fit(dh, d, cov); d2 = d.copy(); d2["ETV5"] = e; b1 = fit(dh, d2, cov + ["ETV5"]); share = 1 - b1[0] / b0[0]
    print(f"  DHRS2 G3 effect: {b0[0]:+.2f} SD (p={b0[3]:.2g}) -> {b1[0]:+.2f} SD (p={b1[3]:.2g}) after adjusting for ETV5 (ETV5 coefficient {b1[5].params['ETV5']:+.2f}, p={b1[5].pvalues['ETV5']:.2g}); attenuation {share*100:.0f}%")
