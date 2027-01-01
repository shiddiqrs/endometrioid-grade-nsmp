import sys, numpy as np, pandas as pd
from scipy import stats
import gseapy as gp
D = sys.argv[1]
L = pd.read_csv(D + "/log2_norm_final_stage.csv", index_col=0); names = pd.read_csv(D + "/gene_names.csv", index_col=0)
L["sym"] = names.gene_name.reindex(L.index).values; L = L.dropna(subset=["sym"]); L["_m"] = L.drop(columns="sym").mean(axis=1)
X = L.sort_values("_m", ascending=False).drop_duplicates("sym").set_index("sym").drop(columns="_m")
pg = gp.get_library("PanglaoDB_Augmented_2021", organism="Human"); az = gp.get_library("Azimuth_Cell_Types_2021", organism="Human")
sets = {"PanglaoDB": {k: pg[k] for k in ["Fibroblasts", "Endothelial Cells", "Smooth Muscle Cells", "Pericytes", "Myofibroblasts", "Stromal Cells"]},
        "Azimuth": {k: az[k] for k in ["Fibroblast CL0000057", "Endothelial CL0000115", "Smooth Muscle CL0000192", "Pericyte CL0000669", "Myofibroblast CL0000186", "Vascular Smooth Muscle CL0000359"]}}
out = pd.DataFrame(index=X.columns)
for src, gs in sets.items():
    ss = gp.ssgsea(data=X, gene_sets=gs, sample_norm_method="rank", outdir=None, min_size=5, max_size=2000, threads=2, verbose=False, no_plot=True)
    t = ss.res2d.pivot(index="Name", columns="Term", values="NES").astype(float).reindex(X.columns)
    z = (t - t.mean()) / t.std(); out[src] = z.mean(axis=1); print(src, "sets used:", list(t.columns))
out["group"] = pd.read_csv(D + "/meta_used.csv", index_col=0).loc[out.index, "group"]
old = pd.read_csv(D + "/stroma_score.csv", index_col=0); out["marker_proxy"] = old.stroma
e = pd.read_csv(D + "/estimate/uec_tbl.txt", sep="\t"); e["pid"] = e.ID.str.slice(0, 12); e = e.drop_duplicates("pid").set_index("pid"); out["ESTIMATE"] = e.Stromal_score
out.to_csv(D + "/stroma_ssgsea.csv")
print("\nSpearman correlations among scores:"); print(out[["PanglaoDB", "Azimuth", "marker_proxy", "ESTIMATE"]].corr(method="spearman").round(2).to_string())
h = out[out.group == "high"]; l = out[out.group == "low"]
for k in ["PanglaoDB", "Azimuth", "marker_proxy"]:
    print(f"{k}: G3 median {h[k].median():.2f} vs G1/2 {l[k].median():.2f}, MWU p={stats.mannwhitneyu(h[k], l[k]).pvalue:.4f}")
