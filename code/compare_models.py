import os, sys, numpy as np, pandas as pd, warnings
warnings.filterwarnings("ignore")
from scipy import stats
D = sys.argv[1]; O = D + "/R_models"
nm = pd.read_csv(D + "/gene_names.csv", index_col=0).gene_name; cn = pd.read_csv(D + "/cptac_gene_names.csv", index_col=0).gene_name
mainT = pd.read_csv(D + "/R_deseq2_tcga_stage.csv", index_col=0); mainC = pd.read_csv(D + "/R_deseq2_cptac_A.csv", index_col=0)
pyfile = {"ageonly": "deg_final_main3.csv", "sens9": "deg_final_sens9stage.csv", "surrogate": "deg_final_surrogate.csv", "batchA": "deg_final_batchA_site.csv", "batchB": "deg_final_batchB_noG3only.csv",
          "stroma_proxy": "deg_final_stroma.csv", "stroma_panglao": "deg_final_stromaP.csv", "stroma_azimuth": "deg_final_stromaA.csv", "cptac_A2": "cptac_deg_A2_nonCNH_subtypeonly.csv", "cptac_B": "cptac_deg_B_allendo_complete.csv"}
label = {"ageonly": "Age only (no stage), n=137", "sens9": "Excluding 9 flagged samples", "surrogate": "Excluding TP53-/POLE-mutated tumours (and 3 outliers)", "batchA": "Tissue source site as covariate (all samples)", "batchB": "Site covariate, G3-only sites (AJ, EO) excluded",
         "stroma_proxy": "+ marker-based stromal score", "stroma_panglao": "+ PanglaoDB ssGSEA stromal score", "stroma_azimuth": "+ Azimuth ssGSEA stromal score", "cptac_A2": "CPTAC-3 non-CN-high, subtype only (n=187)", "cptac_B": "CPTAC-3 all endometrioid, complete cases (n=216)"}
deg = lambda d: d[(d.padj < .05) & (d.lfc_shrunk.abs() > .58)]
rows = []
for tag in ["ageonly", "sens9", "surrogate", "batchA", "batchB", "stroma_proxy", "stroma_panglao", "stroma_azimuth", "cptac_A2", "cptac_B"]:
    f = f"{O}/R_{tag}.csv"
    if not os.path.exists(f): rows.append({"Model": label[tag], "status": "not finished"}); continue
    R = pd.read_csv(f, index_col=0); main = mainC if tag.startswith("cptac") else mainT; names = cn if tag.startswith("cptac") else nm
    c = R.index.intersection(main.index); sa = deg(main.loc[c]); sb = deg(R.loc[c]); both = sa.index.intersection(sb.index)
    r_lfc = np.corrcoef(main.loc[c, "lfc_shrunk"].fillna(0), R.loc[c, "lfc_shrunk"].fillna(0))[0, 1]; rho = stats.spearmanr(main.loc[c, "stat"], R.loc[c, "stat"], nan_policy="omit")[0]
    dir_ag = (np.sign(main.loc[both, "lfc_shrunk"]) == np.sign(R.loc[both, "lfc_shrunk"])).mean() * 100 if len(both) else np.nan
    row = {"Model": label[tag], "n (G3)": "", "padj<0.05": int((R.padj < .05).sum()), "DEGs (R)": len(sb), "shared with main": len(both), "% of main": f"{len(both)/len(sa)*100:.0f}%", "LFC r": round(r_lfc, 2), "Wald rho": round(rho, 2), "same dir.": f"{dir_ag:.1f}%"}
    md = pd.read_csv(f"{O}/{tag}_meta.csv", index_col=0); row["n (G3)"] = f"{len(md)} ({int((md.group=='high').sum())})"
    for g in ["DHRS2", "RBP4"]:
        idx = names.index[names == g]; i = idx[0] if len(idx) else None
        row[g] = f"{R.loc[i,'lfc_shrunk']:+.2f} (FDR {R.loc[i,'padj']:.0e})" if i in R.index else "n/a"
    if tag in pyfile and os.path.exists(D + "/" + pyfile[tag]):
        py = pd.read_csv(D + "/" + pyfile[tag], index_col=0); cc = py.index.intersection(R.index); row["stat r vs PyDESeq2"] = round(np.corrcoef(py.loc[cc, "stat"].fillna(0), R.loc[cc, "stat"].fillna(0))[0, 1], 4)
    rows.append(row)
T = pd.DataFrame(rows); T.to_csv(D + "/tables_final/sensitivity_models_R.csv", index=False); pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30); print(T.to_string(index=False))
print("\nMain R list: TCGA", len(deg(mainT)), "| CPTAC model A", len(deg(mainC)))
