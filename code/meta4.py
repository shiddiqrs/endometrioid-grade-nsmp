import sys, numpy as np, pandas as pd, warnings
warnings.filterwarnings("ignore")
from scipy import stats
from statsmodels.stats.multitest import multipletests
import gseapy as gp
D = sys.argv[1]
disc = pd.read_csv(D + "/deg_final_stage.csv", index_col=0).dropna(subset=["padj"]); disc = disc[disc.gene_name.notna()]
cp = pd.read_csv(D + "/cptac_deg_A_nonCNH_complete.csv", index_col=0).dropna(subset=["stat"]); cp = cp[cp.gene_name.notna()]
g17 = pd.read_csv(D + "/validation_limma_prep.csv", index_col=0).dropna(subset=["t"]); ex = pd.read_csv(D + "/geo2/expo_limma__age.csv", index_col=0).dropna(subset=["t"])
gl = lambda df: df.assign(a=df.stat.abs()).sort_values("a", ascending=False).drop_duplicates("gene_name").set_index("gene_name")
T1, T2 = gl(disc), gl(cp); common = T1.index.intersection(T2.index).intersection(g17.index).intersection(ex.index); print("genes in all four cohorts:", len(common))
zz = lambda p, lfc: stats.norm.isf(np.clip(p, 1e-300, 1) / 2) * np.sign(lfc)
z = pd.DataFrame({"TCGA": zz(T1.loc[common, "pvalue"], T1.loc[common, "log2FoldChange"]), "CPTAC": zz(T2.loc[common, "pvalue"], T2.loc[common, "log2FoldChange"]), "GSE17025": zz(g17.loc[common, "p"], g17.loc[common, "logFC"]), "expO": zz(ex.loc[common, "p"], ex.loc[common, "logFC"])})
n = np.array([136, 178, 79, 82]); w = np.sqrt(n); z["Z_meta"] = (z[["TCGA", "CPTAC", "GSE17025", "expO"]] * w).sum(axis=1) / np.sqrt((w ** 2).sum()); z["p"] = 2 * stats.norm.sf(z.Z_meta.abs()); z["FDR"] = multipletests(z.p, method="fdr_bh")[1]
cols = ["TCGA", "CPTAC", "GSE17025", "expO"]; sgn = np.sign(z.Z_meta); z["n_same_dir"] = sum((np.sign(z[c]) == sgn).astype(int) for c in cols); z["n_sig_same"] = sum(((z[c].abs() > 1.96) & (np.sign(z[c]) == sgn)).astype(int) for c in cols)
cons = z[(z.FDR < .05) & (z.n_same_dir == 4) & (z.n_sig_same >= 3)]
print(f"Stouffer FDR<0.05: {(z.FDR<.05).sum()} | same direction in all 4: {(z.n_same_dir==4).sum()} of {len(z)} ({(z.n_same_dir==4).mean()*100:.0f}%; 12.5% expected by chance) | STRICT CONSENSUS (FDR<0.05, same sign in all 4, nominal P<0.05 in >=3): {len(cons)} (up {(cons.Z_meta>0).sum()}, down {(cons.Z_meta<0).sum()})")
print("top consensus up:", list(cons.sort_values("Z_meta", ascending=False).head(20).index)); print("top consensus down:", list(cons.sort_values("Z_meta").head(20).index))
for g in ["DHRS2", "TBC1D31", "RBP4", "FMO3", "MKI67", "TOP2A", "ESR1", "PGR", "MUC1", "L1CAM", "STAT1", "LOXL4"]:
    if g in z.index: print(f"  {g}: " + ", ".join(f"{c} {z.loc[g,c]:+.1f}" for c in cols) + f" | meta z {z.loc[g,'Z_meta']:+.1f}, FDR {z.loc[g,'FDR']:.2g}, same-dir {int(z.loc[g,'n_same_dir'])}/4, consensus={g in cons.index}")
z.join(pd.Series(z.index.isin(cons.index), index=z.index, name="consensus")).to_csv(D + "/meta_analysis4_genes.csv")
rnk = z.Z_meta.sort_values(ascending=False); gs = gp.prerank(rnk=rnk, gene_sets="MSigDB_Hallmark_2020", min_size=15, max_size=500, permutation_num=1000, seed=7, threads=2, outdir=None, verbose=False).res2d; gs["NES"] = gs.NES.astype(float); gs["FDR q-val"] = gs["FDR q-val"].astype(float); gs.to_csv(D + "/meta_analysis4_hallmark_gsea.csv", index=False)
print("\nHallmark GSEA on 4-cohort meta z (FDR<0.05):"); print(gs[gs["FDR q-val"] < .05].sort_values("NES", ascending=False)[["Term", "NES", "FDR q-val"]].round(3).to_string(index=False))
