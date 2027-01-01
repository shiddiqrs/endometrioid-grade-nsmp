import sys, numpy as np, pandas as pd, warnings
warnings.filterwarnings("ignore")
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import statsmodels.api as sm
from scipy import stats
from cohorts_common import load
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
D = sys.argv[1]; co = load(D); rng = np.random.default_rng(11)
print("=============== 1. ORDINAL TREND (G1 -> G2 -> G3) ===============")
for cname, (S, subs, Z) in co.items():
    cov = (["adv"] if ("adv" in S.columns and S.adv.notna().any()) else []) + subs; n = S.grade.value_counts().sort_index().to_dict(); print(f"\n{cname}: grade counts {n}  (covariates: {cov or 'none'})")
    print(f"  {'outcome':9s} {'slope per grade step (95% CI), p':42s} {'G2 vs G1':20s} {'G3 vs G1':20s} {'G3 vs G2':20s} Spearman")
    for y in ["prolif", "MKI67", "sig720", "ESR1", "PGR", "ER_early", "DHRS2"]:
        d = S[[y, "grade"] + cov].dropna(); ys = (d[y] - d[y].mean()) / d[y].std()
        r1 = sm.OLS(ys, sm.add_constant(d[["grade"] + cov].astype(float))).fit(); ci = r1.conf_int().loc["grade"]
        d2 = d.copy(); d2["G2"] = (d.grade == 2).astype(float); d2["G3"] = (d.grade == 3).astype(float); r2 = sm.OLS(ys, sm.add_constant(d2[["G2", "G3"] + cov].astype(float))).fit(); t32 = r2.t_test("G3 - G2 = 0")
        rho = stats.spearmanr(d.grade, d[y])[0]
        print(f"  {y:9s} {r1.params['grade']:+.2f} ({ci[0]:+.2f},{ci[1]:+.2f}) p={r1.pvalues['grade']:.2g}".ljust(56) + f"{r2.params['G2']:+.2f} (p={r2.pvalues['G2']:.2g})".ljust(21) + f"{r2.params['G3']:+.2f} (p={r2.pvalues['G3']:.2g})".ljust(21) + f"{float(t32.effect[0]):+.2f} (p={float(t32.pvalue):.2g})".ljust(21) + f"{rho:+.2f}")
print("\n=============== 2. IHC-TRANSLATABLE PANEL (train one cohort, test the others) ===============")
FEAT = ["MKI67", "TOP2A", "CCNB1", "BIRC5", "CCNE1", "ESR1", "PGR", "AR", "DHRS2", "MUC1"]
PANELS = {"Ki-67 alone": ["MKI67"], "Ki-67 + ER + PR": ["MKI67", "ESR1", "PGR"], "Ki-67 + TOP2A + ER + PR": ["MKI67", "TOP2A", "ESR1", "PGR"], "Ki-67 + TOP2A + ER + PR + DHRS2": ["MKI67", "TOP2A", "ESR1", "PGR", "DHRS2"],
          "ER + PR + DHRS2 (no proliferation)": ["ESR1", "PGR", "DHRS2"], "All 10 candidate genes": FEAT}
def fit_pred(tr, te, cols, C_=0.5): m = LogisticRegression(C=C_, max_iter=2000, class_weight="balanced").fit(tr[cols], tr.g3); return m.predict_proba(te[cols])[:, 1]
for train in ["TCGA CN-low", "CPTAC-3 non-CN-high"]:
    Str = co[train][0][FEAT + ["g3"]].dropna()
    for test in [k for k in co if k != train]:
        Ste = co[test][0][FEAT + ["g3"]].dropna(); y = Ste.g3.astype(int); boots = []
        while len(boots) < 1000:
            i = rng.choice(len(y), len(y)); 
            if y.iloc[i].nunique() == 2: boots.append(i)
        preds = {k: fit_pred(Str, Ste, c, 0.1 if len(c) > 5 else 0.5) for k, c in PANELS.items()}; base = preds["Ki-67 alone"]
        bs = {k: np.array([roc_auc_score(y.iloc[i], pd.Series(v, index=y.index).iloc[i]) for i in boots]) for k, v in preds.items()}
        print(f"\nTrain {train} (n={len(Str)}, G3 {int(Str.g3.sum())}) -> test {test} (n={len(Ste)}, G3 {int(y.sum())})")
        for k, v in preds.items():
            a = roc_auc_score(y, v); lo, hi = np.percentile(bs[k], [2.5, 97.5]); d = bs[k] - bs["Ki-67 alone"]
            print(f"  {k:38s} AUC {a:.2f} ({lo:.2f}-{hi:.2f})" + ("" if k == "Ki-67 alone" else f" | vs Ki-67 alone {a-roc_auc_score(y,base):+.2f} ({np.percentile(d,2.5):+.2f},{np.percentile(d,97.5):+.2f})"))
