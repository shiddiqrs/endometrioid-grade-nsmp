import sys, json, gzip, numpy as np, pandas as pd, warnings
warnings.filterwarnings("ignore")
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats
import statsmodels.api as sm, gseapy as gp
from cohorts_common import load, collapse, zs
D = sys.argv[1]; FF = D + "/figures_final"
co = dict(load(D, sigfile="deg_final_R_stage.csv")); co = {k: (v[0].rename(columns={"sig720": "sig690"}), v[1], v[2]) for k, v in co.items()}; H = gp.get_library("MSigDB_Hallmark_2020", organism="Human")
R = pd.read_csv(D + "/deg_final_R_stage.csv", index_col=0).dropna(subset=["padj"]); R = R[R.gene_name.notna()].drop_duplicates("gene_name").set_index("gene_name"); sg = R[(R.padj < .05) & (R.lfc_shrunk.abs() > .58)]; UP = [g for g in sg.index if sg.lfc_shrunk[g] > 0]; DN = [g for g in sg.index if sg.lfc_shrunk[g] < 0]
def scores(Z):
    S = pd.DataFrame({"prolif": Z.loc[[g for g in set(H["E2F Targets"] + H["G2-M Checkpoint"]) if g in Z.index]].mean()})
    S["sig690"] = Z.loc[[g for g in UP if g in Z.index]].mean() - Z.loc[[g for g in DN if g in Z.index]].mean()
    for g in ["MKI67", "TOP2A", "ESR1", "PGR", "DHRS2"]:
        if g in Z.index: S[g] = Z.loc[g]
    return S
# expO
ex = pd.read_csv(D + "/geo2/expo_log2_genes.csv", index_col=0); em = pd.read_csv(D + "/geo2/expo_meta.csv", index_col=0); Sx = scores(zs(ex[em.index])); Sx["g3"] = em.g3.astype(float); Sx["age_num"] = em.age_num; co["expO"] = (Sx, ["age_num"], None)
# GSE24537 (same processing as in the validation script)
def gse24537():
    hdr = []
    with gzip.open(D + "/geo2/GSE24537_series_matrix.txt.gz", "rt", encoding="utf-8", errors="ignore") as f:
        for l in f:
            hdr.append(l.rstrip("\n"))
            if l.startswith("!series_matrix_table_begin"): break
        X = pd.read_csv(f, sep="\t", index_col=0)
    X.columns = [c.strip('"') for c in X.columns]; X.index = [str(i).strip('"') for i in X.index]; X = X[~X.index.str.startswith("!")].apply(pd.to_numeric, errors="coerce")
    ids = [x.strip('"') for x in next(l for l in hdr if l.startswith("!Sample_geo_accession")).split("\t")[1:]]
    ch = lambda k: [x.strip('"').split(":", 1)[-1].strip() for x in next(l for l in hdr if l.startswith("!Sample_characteristics_ch1") and k in l.lower()).split("\t")[1:]]
    m = pd.DataFrame({"ct": ch("cell type"), "gr": ch("grade")}, index=ids); m = m[(m.ct == "EAC") & m.gr.isin(["G1", "G3"])]
    ann = pd.read_csv(D + "/geo2/GPL6947.annot.gz", sep="\t", skiprows=28, usecols=["ID", "Gene symbol"], dtype=str, low_memory=False).dropna(subset=["Gene symbol"]); ann = ann[~ann["Gene symbol"].str.contains("///")].set_index("ID")["Gene symbol"]
    X = X[m.index]; X = X[X.index.isin(ann.index)]; X = np.log2(X.clip(lower=-15) + 16); srt = np.sort(X.values, axis=0).mean(axis=1); rk = X.rank(method="first").astype(int) - 1; X = pd.DataFrame(srt[rk.values], index=X.index, columns=X.columns); X = X[X.mean(axis=1) >= X.mean(axis=1).median()]
    Sg = scores(zs(collapse(X, ann))); Sg["g3"] = (m.gr == "G3").astype(float); return Sg
co["GSE24537"] = (gse24537(), [], None)
for _k, (_S, _, _) in co.items(): _S.to_csv(D + "/tables_final/scores_" + _k.replace(" ", "_").replace("/", "-") + ".csv")
def eff(S, y, cov):
    d = S[[y, "g3"] + cov].dropna(); ys = (d[y] - d[y].mean()) / d[y].std(); r = sm.OLS(ys, sm.add_constant(d[["g3"] + cov].astype(float))).fit(); ci = r.conf_int().loc["g3"]; return r.params["g3"], r.bse["g3"], len(d), int(d.g3.sum())
rows = []; order = [("TCGA CN-low", "TCGA CN-low"), ("CPTAC-3 non-CN-high", "CPTAC-3"), ("GSE17025 stage I", "GSE17025"), ("expO", "expO"), ("GSE24537", "GSE24537")]
outs = ["prolif", "MKI67", "TOP2A", "ESR1", "PGR", "DHRS2", "sig690"]
for key, lab in order:
    S, subs, _ = co[key]; cov = ([c for c in ["adv"] if c in S.columns and S.adv.notna().any()] + subs) if key in ("TCGA CN-low", "CPTAC-3 non-CN-high") else subs
    for y in outs:
        if y in S.columns and S[y].notna().sum() > 10: b, se, n, ng = eff(S, y, cov); rows.append((lab, y, b, se, n, ng, "discovery" if lab == "TCGA CN-low" else "independent"))
# TCGA MSI / POLE strata (RSEM, age-adjusted; from the subtype analysis)
T = pd.read_csv(D + "/tcga_allsubtype_scores.csv", index_col=0)
for sb in ["MSI", "POLE"]:
    d = T[T["sub"] == sb].copy()
    for y in ["prolif", "MKI67", "TOP2A", "ESR1", "PGR", "DHRS2"]:
        dd = d[[y, "g3", "age"]].dropna(); ys = (dd[y] - T[y].mean()) / T[y].std(); r = sm.OLS(ys, sm.add_constant(dd[["g3", "age"]].astype(float))).fit(); rows.append((f"TCGA {sb} (RSEM)", y, r.params["g3"], r.bse["g3"], len(dd), int(dd.g3.sum()), "stratum"))
E = pd.DataFrame(rows, columns=["cohort", "outcome", "effect", "se", "n", "n_G3", "kind"]); E["lo"] = E.effect - 1.96 * E.se; E["hi"] = E.effect + 1.96 * E.se; E.to_csv(D + "/tables_final/forest_effects.csv", index=False)
def dl(b, se):
    w = 1 / se ** 2; fe = (w * b).sum() / w.sum(); Q = (w * (b - fe) ** 2).sum(); k = len(b); tau2 = max(0, (Q - (k - 1)) / (w.sum() - (w ** 2).sum() / w.sum())); wr = 1 / (se ** 2 + tau2); re = (wr * b).sum() / wr.sum(); se_re = np.sqrt(1 / wr.sum()); I2 = max(0, (Q - (k - 1)) / Q) * 100 if Q > 0 else 0; return re, se_re, I2, stats.chi2.sf(Q, k - 1)
pooled = {}; print("Pooled random-effects effect of G3 (SD units) across the VALIDATION cohorts (TCGA discovery excluded):")
for y in outs:
    d = E[(E.outcome == y) & (E.kind == "independent")]; re, se, I2, pQ = dl(d.effect.values, d.se.values); pooled[y] = (re, se, I2, len(d)); print(f"  {y:7s}: {re:+.2f} (95% CI {re-1.96*se:+.2f}, {re+1.96*se:+.2f}); k={len(d)}; I2={I2:.0f}%; P(het)={pQ:.2g}")
pd.DataFrame(pooled, index=["pooled_effect", "se", "I2", "k"]).T.to_csv(D + "/tables_final/forest_pooled.csv")
titles = {"prolif": "Proliferation score\n(E2F + G2-M targets)", "MKI67": "MKI67 (Ki-67)", "TOP2A": "TOP2A", "ESR1": "ESR1 (ER)", "PGR": "PGR (PR)", "DHRS2": "DHRS2", "sig690": "690-gene signature"}
rowsl = [l for _, l in order] + ["TCGA MSI (RSEM)", "TCGA POLE (RSEM)"]; fig, axes = plt.subplots(1, 7, figsize=(17, 5.4), sharey=True)
for ax, y in zip(axes, outs):
    for i, lab in enumerate(rowsl):
        r = E[(E.cohort == lab) & (E.outcome == y)]
        if len(r): r = r.iloc[0]; ax.errorbar(r.effect, i, xerr=1.96 * r.se, fmt={"independent": "o", "discovery": "D", "stratum": "s"}[r.kind], color={"independent": "#444444", "discovery": "#c0392b", "stratum": "#999999"}[r.kind], ms=5, capsize=2, lw=1.2)
    re, se, I2, k = pooled[y]; yy = len(rowsl) + .7; ax.fill([re - 1.96 * se, re, re + 1.96 * se, re], [yy, yy + .3, yy, yy - .3], color="#c0392b"); ax.axvline(0, c="k", lw=.6); ax.set_title(titles[y], fontsize=9); ax.set_xlabel("G3 vs G1/G2 (SD units)", fontsize=8); ax.text(re, yy - .75, f"pooled {re:+.2f} (I2={I2:.0f}%)", fontsize=7.5, ha="center", va="bottom")
axes[0].set_yticks(list(range(len(rowsl))) + [len(rowsl) + .7]); axes[0].set_yticklabels([f"{l}" for l in rowsl] + ["Pooled (validation cohorts)"], fontsize=8.5); axes[0].invert_yaxis()
fig.suptitle("Effect of high grade (G3) on proliferation, hormone-receptor and DHRS2 expression (red diamond: TCGA discovery cohort; circles: validation cohorts, pooled by random effects [red polygon]; squares: TCGA subtype strata, not pooled)", fontsize=9.5, x=0.01, ha="left"); plt.tight_layout(rect=[0, 0, 1, .94]); plt.savefig(FF + "/Figure4_forest.png", dpi=300); plt.savefig(FF + "/Figure4_forest.pdf"); plt.close(); print("Figure 4 saved")
