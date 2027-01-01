import sys, numpy as np, pandas as pd, warnings
warnings.filterwarnings("ignore")
from sklearn.metrics import roc_auc_score
from scipy import stats
D = sys.argv[1]; TT = D + "/tables_final"; rng = np.random.default_rng(5)
# ---------------- Table 1
T1 = pd.DataFrame([
 ["TCGA-UCEC, CN-low endometrioid (discovery)", "RNA-seq (Illumina; GDC STAR counts)", 136, "54 / 58 / 24", "I 104; II-IV 32", "TCGA label CN-low (NSMP-equivalent)", "Age- and stage-adjusted DESeq2; 3 outlier samples removed"],
 ["CPTAC-3 UCEC, non-CN-high endometrioid", "RNA-seq (GDC STAR counts); proteome and phosphoproteome (PDC) for 94 tumours", "178 (complete cases; 187 with G1-G3)", "64 / 96 / 27 (n = 187)", "I vs II-IV (complete cases)", "Estimated from mutation and copy-number data: NSMP-like 92, hypermutated 78, ambiguous 8", "Subtype estimated by us; only 4 NSMP-like G3 tumours"],
 ["GSE17025, stage I endometrioid", "Affymetrix U133 Plus 2 (laser capture, scrape and other preparations)", 79, "30 / 33 / 16", "All stage I", "Not available", "Moderated t-test adjusted for sample preparation"],
 ["expO (GSE2109), uterine endometrioid", "Affymetrix U133 Plus 2", 82, "17 / 41 / 24", "Available for 74 (I vs II-IV)", "Not available", "Tissue bank; ER/PR fields empty for uterine samples"],
 ["GSE24537, early-stage endometrioid adenocarcinoma", "Illumina HT-12 v3", 22, "11 / 0 / 11", "Early stage", "Not available", "Only G1 and G3; probes with low expression removed"],
 ["GSE115810 (reported, not pooled)", "Affymetrix U133A", 24, "7 / 11 / 6", "Not available", "Not available", "Histology not stated; very small; did not replicate"],
 ["TCGA-UCEC all subtypes (RSEM, subtype check)", "RNA-seq (RSEM, cBioPortal; 714 genes)", "381 (endometrioid, grade G1-G3)", "CN-low 113/27; MSI 65/76; POLE 16/29; CN-high 11/44 (G1/G2 vs G3)", "Not adjusted", "TCGA subtypes", "Age-adjusted; reduced gene set"]],
 columns=["Cohort", "Platform / data", "n analysed", "Grade G1 / G2 / G3", "Stage", "Molecular subtype", "Notes"]); T1.to_csv(TT + "/Table1_cohorts.csv", index=False)
# ---------------- Table 2
FE = pd.read_csv(TT + "/forest_effects.csv"); conc = pd.read_csv(TT + "/gene_concordance_R_signature.csv", index_col=0); hm = pd.read_csv(TT + "/hallmark_NES_all_cohorts.csv", index_col=0)
R = pd.read_csv(D + "/deg_final_R_stage.csv", index_col=0).dropna(subset=["padj"]); R = R[R.gene_name.notna()].drop_duplicates("gene_name").set_index("gene_name"); sig = R[(R.padj < .05) & (R.lfc_shrunk.abs() > .58)]
g24 = pd.read_csv(D + "/geo2/gse24537_limma_grade_only.csv", index_col=0); s = sig[sig.index.isin(g24.index)]; r = g24.loc[s.index]; ag = np.sign(r.logFC) == np.sign(s.lfc_shrunk); conc.loc["GSE24537"] = [len(s), ag.mean(), int(((r.p < .05) & ag).sum()), stats.spearmanr(s.lfc_shrunk, r.t)[0]]
names = {"TCGA CN-low": "TCGA CN-low (discovery)", "CPTAC-3": "CPTAC-3 non-CN-high", "GSE17025": "GSE17025", "expO": "expO", "GSE24537": "GSE24537"}
files = {"TCGA CN-low": "scores_TCGA_CN-low.csv", "CPTAC-3": "scores_CPTAC-3_non-CN-high.csv", "GSE17025": "scores_GSE17025_stage_I.csv", "expO": "scores_expO.csv", "GSE24537": "scores_GSE24537.csv"}
hmcols = {"CPTAC-3": "CPTAC-3 non-CN-high", "GSE17025": "GSE17025 stage I", "expO": "expO", "GSE24537": "GSE24537 (G3 vs G1)"}
def auc_ci(x, y):
    a = roc_auc_score(y, x); bs = []
    for _ in range(500):
        i = rng.choice(len(y), len(y))
        if len(set(y.iloc[i])) == 2: bs.append(roc_auc_score(y.iloc[i], x.iloc[i]))
    return a, np.percentile(bs, 2.5), np.percentile(bs, 97.5)
rows = []
for k, f in files.items():
    S = pd.read_csv(TT + "/" + f, index_col=0); y = S.g3.astype(int); fe = FE[(FE.cohort == k) & (FE.outcome == "prolif")].iloc[0]
    row = {"Cohort": names[k], "n (G3)": f"{int(fe.n)} ({int(fe.n_G3)})"}
    if k in conc.index: row["Discovery DEGs measurable"] = int(conc.loc[k, "measurable_DEGs"]); row["Same direction"] = f"{conc.loc[k,'same_direction']*100:.0f}%"; row["Replicated, P<0.05"] = int(conc.loc[k, "replicated_P<0.05"]); row["Spearman rho"] = round(conc.loc[k, "spearman_rho"], 2)
    else: row.update({"Discovery DEGs measurable": "-", "Same direction": "-", "Replicated, P<0.05": "-", "Spearman rho": "-"})
    if k in hmcols:
        c = hmcols[k]; row["Hallmark sets replicated (of 16)"] = int(((hm[c + " FDR"] < .05) & (np.sign(hm[c]) == np.sign(hm["TCGA CN-low (discovery)"]))).sum())
    else: row["Hallmark sets replicated (of 16)"] = "-"
    for col, lab, inv in [("sig690", "AUC 690-gene signature", False), ("prolif", "AUC proliferation score", False), ("MKI67", "AUC MKI67", False), ("PGR", "AUC low PGR", True), ("DHRS2", "AUC DHRS2", False)]:
        if col in S.columns and S[col].notna().sum() > 10:
            x = -S[col] if inv else S[col]; a, lo, hi = auc_ci(x.dropna(), y[x.notna()]); row[lab] = f"{a:.2f} ({lo:.2f}-{hi:.2f})" + ("*" if k == "TCGA CN-low" and col == "sig690" else "")
        else: row[lab] = "not measurable"
    rows.append(row)
T2 = pd.DataFrame(rows); T2.to_csv(TT + "/Table2_validation_summary.csv", index=False)
# ---------------- Table 3: meta-analysis top genes
M = pd.read_csv(D + "/meta_analysis4_genes.csv", index_col=0); cons = M[M.consensus]
def fmt(df): return pd.DataFrame({"Gene": df.index, "z TCGA": df.TCGA.round(1).values, "z CPTAC-3": df.CPTAC.round(1).values, "z GSE17025": df.GSE17025.round(1).values, "z expO": df.expO.round(1).values, "Meta z": df.Z_meta.round(1).values, "FDR": [f"{v:.1e}" for v in df.FDR], "Cohorts same direction": df.n_same_dir.astype(int).values})
up = fmt(cons.sort_values("Z_meta", ascending=False).head(15)); up.insert(0, "Direction in G3", "Higher"); dn = fmt(cons.sort_values("Z_meta").head(15)); dn.insert(0, "Direction in G3", "Lower")
keyg = fmt(M.loc[[g for g in ["MKI67", "TOP2A", "ESR1", "PGR", "MUC1", "STAT1", "RBP4", "L1CAM"] if g in M.index]]); keyg.insert(0, "Direction in G3", ["Key gene"] * len(keyg))
T3 = pd.concat([up, dn, keyg]); T3.to_csv(TT + "/Table3_meta_analysis_genes.csv", index=False)
print("Table 2:\n", T2.to_string(index=False)); print("\nTable 3 (first rows):\n", T3.head(5).to_string(index=False))
