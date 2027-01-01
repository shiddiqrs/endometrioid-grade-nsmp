import sys, numpy as np, pandas as pd, warnings
warnings.filterwarnings("ignore")
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats
D = sys.argv[1]; FF = D + "/figures_final"
nm = pd.read_csv(D + "/gene_names.csv", index_col=0).gene_name; cn = pd.read_csv(D + "/cptac_gene_names.csv", index_col=0).gene_name
def gl(df, names, stat="stat"):
    df = df.copy(); df["gene_name"] = names.reindex(df.index); df = df[df.gene_name.notna()].dropna(subset=[stat]); return df.assign(a=df[stat].abs()).sort_values("a", ascending=False).drop_duplicates("gene_name").set_index("gene_name")
T = gl(pd.read_csv(D + "/R_deseq2_tcga_stage.csv", index_col=0), nm); C = gl(pd.read_csv(D + "/R_deseq2_cptac_A.csv", index_col=0), cn)
G17 = pd.read_csv(D + "/limmaR_GSE17025_prep_default.csv", index_col=0); EX = pd.read_csv(D + "/limmaR_expO_age_default.csv", index_col=0)
sig = T[(T.padj < .05) & (T.lfc_shrunk.abs() > .58)]
tab = pd.read_csv(D + "/tables_final/hallmark_NES_all_cohorts.csv", index_col=0); cohs = ["TCGA CN-low (discovery)", "CPTAC-3 non-CN-high", "GSE17025 stage I", "expO", "GSE24537 (G3 vs G1)"]
NES = tab[cohs]; FDR = tab[[c + " FDR" for c in cohs]]; FDR.columns = cohs; disc16 = NES.iloc[:, 0]
# Fig 2
fig, ax = plt.subplots(1, 2, figsize=(13, 5.6), gridspec_kw={"width_ratios": [1.05, 1]}); x, y = T.lfc_shrunk, -np.log10(T.padj.clip(lower=1e-300)); s = (T.padj < .05) & (T.lfc_shrunk.abs() > .58); a = ax[0]
a.scatter(x[~s], y[~s], s=4, c="#c8c8c8", lw=0); a.scatter(x[s & (x > 0)], y[s & (x > 0)], s=7, c="#c0392b", lw=0, label=f"Higher in G3 (n={int((s&(x>0)).sum())})"); a.scatter(x[s & (x < 0)], y[s & (x < 0)], s=7, c="#2c7fb8", lw=0, label=f"Lower in G3 (n={int((s&(x<0)).sum())})")
offs = {"DHRS2": (-48, -2), "FMO3": (4, 2), "TBC1D31": (-22, 6), "RBP4": (-30, 6), "NKX6-1": (5, -8), "LOXL4": (-30, 7), "SLC38A8": (4, 3), "ALPK3": (4, 3), "DLX4": (-26, 5)}
for g, o in offs.items():
    if g in T.index: a.annotate(g, (x[g], y[g]), fontsize=8, xytext=o, textcoords="offset points")
for v in (.58, -.58): a.axvline(v, ls="--", c="k", lw=.5)
a.axhline(-np.log10(.05), ls="--", c="k", lw=.5); a.set_xlabel("Shrunken log2 fold change (G3 vs G1/G2)"); a.set_ylabel("-log10 adjusted P"); a.legend(frameon=False, fontsize=8, loc="upper left"); a.set_title("A  Differential expression, TCGA CN-low endometrioid\n(DESeq2, age- and stage-adjusted; 24 G3 vs 112 G1/G2)", fontsize=10, loc="left")
d = disc16.sort_values(); b = ax[1]; b.barh(range(len(d)), d.values, color=["#c0392b" if v > 0 else "#2c7fb8" for v in d.values]); b.set_yticks(range(len(d))); b.set_yticklabels([t.replace("  ", " ") for t in d.index], fontsize=8); b.axvline(0, c="k", lw=.6); b.set_xlabel("Normalised enrichment score (G3 vs G1/G2)"); b.set_title("B  MSigDB Hallmark gene sets (FDR < 0.05)", fontsize=10, loc="left")
plt.tight_layout(); plt.savefig(FF + "/Figure2_discovery.png", dpi=300); plt.savefig(FF + "/Figure2_discovery.pdf"); plt.close()
# Fig 3
fig = plt.figure(figsize=(14, 8.2)); gs_ = fig.add_gridspec(2, 3, height_ratios=[1, 1.15])
def conc(ax, v, stat, pcol, lab):
    s2 = sig[sig.index.isin(v.index)]; vv = v.loc[s2.index]; yv = vv[stat]; ag = np.sign(yv) == np.sign(s2.lfc_shrunk); rp = ag & (vv[pcol] < .05); rho = stats.spearmanr(s2.lfc_shrunk, yv)[0]
    ax.scatter(s2.lfc_shrunk[~ag], yv[~ag], s=8, c="#bbbbbb", lw=0); ax.scatter(s2.lfc_shrunk[ag & ~rp], yv[ag & ~rp], s=8, c="#7fb3d5", lw=0); ax.scatter(s2.lfc_shrunk[rp], yv[rp], s=11, c="#c0392b", lw=0)
    for g, o in {"DHRS2": (-40, 3), "RBP4": (3, 3), "TBC1D31": (3, 3)}.items():
        if g in s2.index: ax.annotate(g, (s2.lfc_shrunk[g], yv[g]), fontsize=7.5, xytext=o, textcoords="offset points")
    ax.axhline(0, c="k", lw=.4); ax.axvline(0, c="k", lw=.4); ax.set_xlabel("Discovery shrunken log2FC"); ax.set_ylabel("Validation statistic"); ax.set_title(f"{lab}\n{len(s2)} genes; {ag.mean()*100:.0f}% same direction;\n{int(rp.sum())} replicated (P<0.05); rho = {rho:.2f}", fontsize=8.5, loc="left")
conc(fig.add_subplot(gs_[0, 0]), G17, "t", "P.Value", "A  GSE17025 (limma t)"); conc(fig.add_subplot(gs_[0, 1]), EX, "t", "P.Value", "B  expO (limma t)"); conc(fig.add_subplot(gs_[0, 2]), C, "stat", "pvalue", "C  CPTAC-3 (DESeq2 Wald)")
h = fig.add_subplot(gs_[1, :]); order = NES.iloc[:, 0].sort_values().index; M = NES.loc[order].T.values; F = FDR.loc[order].T.values; im = h.imshow(M, aspect="auto", cmap="RdBu_r", vmin=-4, vmax=4)
h.set_xticks(range(len(order))); h.set_xticklabels([t.replace("  ", " ") for t in order], rotation=55, ha="right", fontsize=8); h.set_yticks(range(len(cohs))); h.set_yticklabels(cohs, fontsize=9)
for i in range(M.shape[0]):
    for j in range(M.shape[1]): h.text(j, i, f"{M[i,j]:.1f}" + ("*" if F[i, j] < .05 else ""), ha="center", va="center", fontsize=7, color="white" if abs(M[i, j]) > 2.6 else "black")
h.set_title("D  Hallmark NES in each cohort (* FDR < 0.05); sets significant in the discovery cohort", fontsize=9.5, loc="left"); plt.colorbar(im, ax=h, shrink=.7, label="NES"); plt.tight_layout(); plt.savefig(FF + "/Figure3_validation.png", dpi=300); plt.savefig(FF + "/Figure3_validation.pdf"); plt.close(); print("figures 2 and 3 redrawn")
