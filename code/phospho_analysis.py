import sys, json, re, time, urllib.request, urllib.parse, numpy as np, pandas as pd, warnings
warnings.filterwarnings("ignore")
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
D = sys.argv[1]
GENES = ["RB1", "RPS6", "EIF4EBP1", "AKT1", "MTOR", "RPS6KB1", "AKT1S1", "PGR", "ESR1", "MAPK1", "MAPK3", "GSK3B", "FOXO3", "CDK1", "PTEN", "TP53", "MKI67", "TOP2A"]
def eu(ep, **kw):
    u = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/" + ep + "?" + urllib.parse.urlencode(kw); time.sleep(0.4); return json.load(urllib.request.urlopen(u, timeout=60))
acc2gene = {}
for g in GENES:
    try:
        ids = eu("esearch.fcgi", db="protein", term=f'{g}[Gene Name] AND "Homo sapiens"[Organism] AND refseq[filter]', retmax=40, retmode="json")["esearchresult"]["idlist"]
        if not ids: continue
        s = eu("esummary.fcgi", db="protein", id=",".join(ids), retmode="json")["result"]
        for i in ids:
            a = s[i].get("caption") or s[i].get("accessionversion", ""); v = s[i].get("accessionversion", a)
            if v.startswith("NP_"): acc2gene[v.split(".")[0]] = g
    except Exception as e: print("NCBI mapping failed for", g, str(e)[:80])
print("RefSeq protein accessions mapped:", len(acc2gene), "for", len(set(acc2gene.values())), "genes")
# phospho matrix
q = json.load(open(D + "/pdc/PDC000126_log2_ratio.json"))["data"]["quantDataMatrix"]
PH = pd.DataFrame(q[1:], columns=q[0]).set_index("Phosphosite/Aliquot").apply(pd.to_numeric, errors="coerce"); PH.columns = [c.split(":")[-1] for c in PH.columns]
mp = json.load(open(D + "/pdc/pdc_case_sample_aliquot.json"))["data"]["paginatedCasesSamplesAliquots"]["casesSamplesAliquots"]
al = {a["aliquot_submitter_id"]: (r["case_submitter_id"], s["sample_type"]) for r in mp for s in r["samples"] for a in s["aliquots"]}
tum = [c for c in PH.columns if al.get(c, (None, None))[1] == "Primary Tumor"]; X = PH[tum]; X.columns = [al[c][0] for c in tum]; X = X.T.groupby(level=0).mean().T
site = pd.Series(X.index.str.split(":").str[0].str.split(".").str[0], index=X.index); X["gene"] = site.map(acc2gene); X["site"] = X.index.str.split(":").str[1]; X = X.dropna(subset=["gene"]); print("phosphosites on target genes:", len(X), X.gene.value_counts().to_dict())
cl = pd.read_csv(D + "/cptac_subtype_estimates.csv", index_col=0); M = pd.read_csv(D + "/cptac_meta.csv", index_col=0)
cases = [c for c in X.columns if c not in ("gene", "site") and c in cl.index and c in M.index]
meta = M.loc[cases, ["group", "sub4", "stage_grp"]].copy(); meta["g3"] = (meta.group == "high").astype(float); meta["adv"] = (meta.stage_grp == "II-IV").astype(float).where(meta.stage_grp.notna())
meta["sub_hyper"] = (meta.sub4 == "hyper").astype(float); meta["sub_amb"] = (meta.sub4 == "amb").astype(float); meta["sub_CNH"] = (meta.sub4 == "CNH").astype(float)
# protein matrix for normalisation
qp = json.load(open(D + "/pdc/PDC000125_log2_ratio.json"))["data"]["quantDataMatrix"]; P = pd.DataFrame(qp[1:], columns=qp[0]).set_index("Gene/Aliquot").apply(pd.to_numeric, errors="coerce"); P.columns = [c.split(":")[-1] for c in P.columns]
pt = [c for c in P.columns if al.get(c, (None, None))[1] == "Primary Tumor"]; P = P[pt]; P.columns = [al[c][0] for c in pt]; P = P.T.groupby(level=0).mean().T
def fit(y, cov, d):
    x = pd.concat([y.rename("y"), d[["g3"] + cov]], axis=1).dropna()
    if len(x) < 25 or x.g3.sum() < 5: return None
    ys = (x.y - x.y.mean()) / x.y.std(); r = sm.OLS(ys, sm.add_constant(x[["g3"] + cov].astype(float))).fit(); ci = r.conf_int().loc["g3"]; return r.params["g3"], ci[0], ci[1], r.pvalues["g3"], len(x), int(x.g3.sum())
rows = []
for idx, r in X.iterrows():
    y = r[cases].astype(float)
    if y.notna().sum() < 0.5 * len(cases): continue
    g = r["gene"]; ynorm = (y - P.loc[g, cases]) if g in P.index else None
    for lab, cov, d in [("nonCNH", ["adv", "sub_hyper", "sub_amb"], meta[meta.sub4.isin(["NSMP", "hyper", "amb"])]), ("all", ["adv", "sub_hyper", "sub_amb", "sub_CNH"], meta)]:
        for kind, yy in [("raw", y), ("protein-normalised", ynorm)]:
            if yy is None: continue
            f = fit(yy, cov, d)
            if f: rows.append(dict(gene=g, site=r["site"], cohort=lab, kind=kind, effect=f[0], lo=f[1], hi=f[2], p=f[3], n=f[4], n_g3=f[5]))
R = pd.DataFrame(rows); R.to_csv(D + "/pdc/phospho_grade_effects.csv", index=False)
print("tested site x model combinations:", len(R))
for cohort in ["all", "nonCNH"]:
    for kind in ["raw", "protein-normalised"]:
        d = R[(R.cohort == cohort) & (R.kind == kind)].copy(); d["FDR"] = multipletests(d.p, method="fdr_bh")[1]
        print(f"\n=== {cohort}, {kind}: {len(d)} sites, FDR<0.05: {(d.FDR<.05).sum()}; nominal p<0.05: {(d.p<.05).sum()} ===")
        print(d.sort_values("p").head(10)[["gene", "site", "effect", "lo", "hi", "p", "FDR", "n", "n_g3"]].round(3).to_string(index=False))
canon = {"RPS6": ["s235", "s236", "s240", "s244", "s247"], "EIF4EBP1": ["t37", "t46", "s65", "t70"], "RB1": ["s780", "s795", "s807", "s811"], "AKT1": ["s473", "t308"], "MTOR": ["s2448"], "RPS6KB1": ["t389"], "AKT1S1": ["t246"], "PGR": ["s81", "s294", "s400"], "ESR1": ["s118", "s167"]}
print("\nCanonical mTORC1/PI3K/cell-cycle/hormone phosphosites (all endometrioid, protein-normalised if available):")
for g, ss in canon.items():
    for s in ss:
        d = R[(R.gene == g) & (R.site == s) & (R.cohort == "all")]
        for _, z in d.iterrows(): print(f"  {g} {s} [{z.kind}]: {z.effect:+.2f} ({z.lo:+.2f},{z.hi:+.2f}) p={z.p:.2g} n={z.n}")
