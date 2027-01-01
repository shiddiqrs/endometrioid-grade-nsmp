import sys, json, urllib.request, numpy as np, pandas as pd, warnings
warnings.filterwarnings("ignore")
from scipy import stats
import statsmodels.api as sm, statsmodels.formula.api as smf, gseapy as gp
D = sys.argv[1]
def api(path, body=None):
    r = urllib.request.Request("https://www.cbioportal.org/api/" + path, json.dumps(body).encode() if body else None, {"Content-Type": "application/json", "Accept": "application/json"}); return json.load(urllib.request.urlopen(r, timeout=300))
H = gp.get_library("MSigDB_Hallmark_2020", organism="Human")
SETS = {"prolif": H["E2F Targets"] + H["G2-M Checkpoint"], "ER_early": H["Estrogen Response Early"], "IFNg": H["Interferon Gamma Response"]}
single = ["DHRS2", "ESR1", "PGR", "MKI67", "TOP2A"]; allg = sorted(set(sum(SETS.values(), [])) | set(single))
gm = api("genes/fetch?geneIdType=HUGO_GENE_SYMBOL&projection=SUMMARY", allg); sym2e = {g["hugoGeneSymbol"]: g["entrezGeneId"] for g in gm}; e2sym = {v: k for k, v in sym2e.items()}; print("genes requested:", len(allg), "resolved:", len(sym2e))
rows = []; ids = list(sym2e.values())
for i in range(0, len(ids), 150):
    x = api("molecular-profiles/ucec_tcga_pan_can_atlas_2018_rna_seq_v2_mrna/molecular-data/fetch?projection=SUMMARY", {"sampleListId": "ucec_tcga_pan_can_atlas_2018_all", "entrezGeneIds": ids[i:i + 150]})
    rows += [(r["patientId"], e2sym[r["entrezGeneId"]], r["value"]) for r in x]
E = pd.DataFrame(rows, columns=["pid", "g", "v"]).drop_duplicates(["pid", "g"]).pivot(index="g", columns="pid", values="v").astype(float); print("expression matrix:", E.shape)
clin = pd.read_csv(D + "/clinical.csv", index_col=0)
keep = clin[(clin.CANCER_TYPE_DETAILED == "Uterine Endometrioid Carcinoma") & clin.GRADE.isin(["G1", "G2", "G3"]) & clin.SUBTYPE.notna()].index.intersection(E.columns)
cl = clin.loc[keep]; L = np.log2(E[keep] + 1); Z = L.sub(L.mean(axis=1), axis=0).div(L.std(axis=1), axis=0)
S = pd.DataFrame({k: Z.loc[[g for g in set(v) if g in Z.index]].mean() for k, v in SETS.items()}); 
for g in single: S[g] = Z.loc[g]
S["g3"] = (cl.GRADE == "G3").astype(float); S["sub"] = cl.SUBTYPE.str.replace("UCEC_", ""); S["age"] = pd.to_numeric(cl.AGE, errors="coerce")
print("endometrioid tumours with grade and subtype:", len(S)); print(pd.crosstab(S["sub"], S.g3.map({0: "G1/2", 1: "G3"})).to_string())
def eff(d, y):
    d = d[[y, "g3", "age"]].dropna(); ys = (d[y] - S[y].mean()) / S[y].std(); r = sm.OLS(ys, sm.add_constant(d[["g3", "age"]].astype(float))).fit(); ci = r.conf_int().loc["g3"]; return r.params["g3"], ci[0], ci[1], r.pvalues["g3"], r.bse["g3"], len(d), int(d.g3.sum())
print("\nGrade effect (G3 vs G1/G2) by molecular subtype, adjusted for age; SD units of the pooled endometrioid distribution")
for y in ["prolif", "MKI67", "TOP2A", "ESR1", "PGR", "ER_early", "IFNg", "DHRS2"]:
    out = {}; line = f"{y:9s}"
    for sb in ["CN_LOW", "MSI", "POLE", "CN_HIGH"]:
        d = S[S["sub"] == sb]
        if d.g3.sum() < 5 or (1 - d.g3).sum() < 5: line += f" | {sb}: too few ({int(d.g3.sum())} G3/{int((1-d.g3).sum())} low)"; continue
        b, lo, hi, p, se, n, ng = eff(d, y); out[sb] = (b, se); line += f" | {sb}: {b:+.2f} ({lo:+.2f},{hi:+.2f}) p={p:.2g}"
    # heterogeneity across the three informative subtypes (fixed-effect Q, random-effects DL)
    ks = [k for k in ["CN_LOW", "MSI", "POLE"] if k in out]
    if len(ks) == 3:
        b = np.array([out[k][0] for k in ks]); v = np.array([out[k][1] ** 2 for k in ks]); w = 1 / v; fe = (w * b).sum() / w.sum(); Q = (w * (b - fe) ** 2).sum(); I2 = max(0, (Q - 2) / Q) * 100; tau2 = max(0, (Q - 2) / (w.sum() - (w ** 2).sum() / w.sum())); wr = 1 / (v + tau2); re = (wr * b).sum() / wr.sum(); se_re = np.sqrt(1 / wr.sum())
        line += f"\n{'':9s}   -> pooled (CN-low, MSI, POLE) random-effects {re:+.2f} (p={2*stats.norm.sf(abs(re/se_re)):.2g}); heterogeneity Q p={stats.chi2.sf(Q, 2):.2g}, I2={I2:.0f}%"
    print(line)
S.to_csv(D + "/tcga_allsubtype_scores.csv")
