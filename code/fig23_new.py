import sys, numpy as np, pandas as pd, warnings
warnings.filterwarnings("ignore")
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats
plt.rcParams.update({"font.family":"Arial","font.size":8,"axes.linewidth":0.8})
# Working data directory, relative to the repository root.
DATA_DIR = "data"
D=DATA_DIR
nm=pd.read_csv(D+"/gene_names.csv",index_col=0).gene_name; cn=pd.read_csv(D+"/cptac_gene_names.csv",index_col=0).gene_name
def gl(df,names,stat="stat"):
    df=df.copy(); df["gene_name"]=names.reindex(df.index); df=df[df.gene_name.notna()].dropna(subset=[stat]); return df.assign(a=df[stat].abs()).sort_values("a",ascending=False).drop_duplicates("gene_name").set_index("gene_name")
T=gl(pd.read_csv(D+"/R_deseq2_tcga_stage.csv",index_col=0),nm); C=gl(pd.read_csv(D+"/R_deseq2_cptac_A.csv",index_col=0),cn)
G17=pd.read_csv(D+"/limmaR_GSE17025_prep_default.csv",index_col=0); EX=pd.read_csv(D+"/limmaR_expO_age_default.csv",index_col=0)
sig=T[(T.padj<.05)&(T.lfc_shrunk.abs()>.58)]
tab=pd.read_csv(D+"/tables_final/hallmark_NES_all_cohorts.csv",index_col=0)
cohs=["TCGA CN-low (discovery)","CPTAC-3 non-CN-high","GSE17025 stage I","expO","GSE24537 (G3 vs G1)"]
NES=tab[cohs]; FDR=tab[[c+" FDR" for c in cohs]]; FDR.columns=cohs; disc=NES.iloc[:,0]
RED="#b22222"; BLUE="#2c6fa8"
# ---------- Figure 2
fig,ax=plt.subplots(1,2,figsize=(7.4,3.7),gridspec_kw={"width_ratios":[1.08,1]})
x,y=T.lfc_shrunk,-np.log10(T.padj.clip(lower=1e-300)); s=(T.padj<.05)&(T.lfc_shrunk.abs()>.58); a=ax[0]
a.scatter(x[~s],y[~s],s=3,c="#cfcfcf",lw=0,rasterized=True)
a.scatter(x[s&(x>0)],y[s&(x>0)],s=5,c=RED,lw=0,label=f"Higher in G3 (n = {int((s&(x>0)).sum())})")
a.scatter(x[s&(x<0)],y[s&(x<0)],s=5,c=BLUE,lw=0,label=f"Lower in G3 (n = {int((s&(x<0)).sum())})")
offs={"DHRS2":(-36,-3),"FMO3":(5,1),"TBC1D31":(5,2),"RBP4":(-4,7),"NKX6-1":(5,-8),"LOXL4":(-26,6),"SLC38A8":(5,-9),"ALPK3":(4,4),"DLX4":(7,-10)}
for g,o in offs.items():
    if g in T.index: a.annotate(g,(x[g],y[g]),fontsize=6.8,xytext=o,textcoords="offset points",style="italic")
for v in (.58,-.58): a.axvline(v,ls="--",c="k",lw=.5)
a.axhline(-np.log10(.05),ls="--",c="k",lw=.5)
a.set_xlim(-3.3,5.9); a.set_xlabel("Shrunken log2 fold change (G3 vs G1/G2)"); a.set_ylabel("−log10 adjusted P")
a.legend(frameon=False,fontsize=7,loc="upper left",bbox_to_anchor=(0.36,0.98),handletextpad=0.2,borderaxespad=0.2,markerscale=1.6)
a.set_title("A  Differential expression",fontsize=9,loc="left",fontweight="bold")
for sp in ("top","right"): a.spines[sp].set_visible(False)
d=disc.sort_values(); b=ax[1]
b.barh(range(len(d)),d.values,color=[RED if v>0 else BLUE for v in d.values],height=0.72)
b.set_yticks(range(len(d))); b.set_yticklabels([t.replace("  "," ") for t in d.index],fontsize=7.2); b.axvline(0,c="k",lw=.6)
b.set_xlabel("Normalised enrichment score (G3 vs G1/G2)"); b.set_title("B  Hallmark gene sets, FDR < 0.05",fontsize=9,loc="left",fontweight="bold")
for sp in ("top","right"): b.spines[sp].set_visible(False)
plt.tight_layout(w_pad=1.2); plt.savefig("Figure2_new.png",dpi=300); plt.savefig("Figure2_new.pdf"); plt.close()
# ---------- Figure 3
fig=plt.figure(figsize=(7.4,8.0)); gs=fig.add_gridspec(1,3,left=0.09,right=0.98,top=0.92,bottom=0.68,wspace=0.42)
def conc(ax,v,stat,pcol,lab,sub,offs):
    s2=sig[sig.index.isin(v.index)]; vv=v.loc[s2.index]; yv=vv[stat]; ag=np.sign(yv)==np.sign(s2.lfc_shrunk); rp=ag&(vv[pcol]<.05); rho=stats.spearmanr(s2.lfc_shrunk,yv)[0]
    ax.scatter(s2.lfc_shrunk[~ag],yv[~ag],s=5,c="#bdbdbd",lw=0); ax.scatter(s2.lfc_shrunk[ag&~rp],yv[ag&~rp],s=5,c="#8fb8d9",lw=0); ax.scatter(s2.lfc_shrunk[rp],yv[rp],s=7,c=RED,lw=0)
    for g,o in offs.items():
        if g in s2.index: ax.annotate(g,(s2.lfc_shrunk[g],yv[g]),fontsize=6.6,xytext=o,textcoords="offset points",style="italic",bbox=dict(fc="white",ec="none",pad=0.3,alpha=0.8))
    ax.axhline(0,c="k",lw=.4); ax.axvline(0,c="k",lw=.4); ax.set_xlabel("Discovery log2 fold change",fontsize=7.5); ax.set_ylabel(sub,fontsize=7.5)
    ax.set_title(f"{lab}\n{len(s2)} genes; {ag.mean()*100:.0f}% same direction\n{int(rp.sum())} replicated (P < 0.05); ρ = {rho:.2f}",fontsize=7.2,loc="left")
    ax.tick_params(labelsize=7)
    for sp in ("top","right"): ax.spines[sp].set_visible(False)
conc(fig.add_subplot(gs[0,0]),G17,"t","P.Value","A  GSE17025","Moderated t",{"DHRS2":(-34,-9),"RBP4":(-8,5),"TBC1D31":(5,-9)})
conc(fig.add_subplot(gs[0,1]),EX,"t","P.Value","B  expO","Moderated t",{"DHRS2":(-38,6),"RBP4":(5,-10),"TBC1D31":(6,-13)})
conc(fig.add_subplot(gs[0,2]),C,"stat","pvalue","C  CPTAC-3","Wald statistic",{"DHRS2":(-38,-9),"RBP4":(5,5),"TBC1D31":(5,7)})
for ax_ in fig.axes[:3]:
    ax_.title.set_fontweight("normal")
h=fig.add_axes([0.27,0.03,0.50,0.47]); order=NES.iloc[:,0].sort_values(ascending=False).index
M=NES.loc[order].values; F=FDR.loc[order].values
im=h.imshow(M,aspect="auto",cmap="RdBu_r",vmin=-4,vmax=4)
h.set_yticks(range(len(order))); h.set_yticklabels([t.replace("  "," ") for t in order],fontsize=7.4)
h.set_xticks(range(len(cohs))); h.set_xticklabels(["TCGA CN-low\n(discovery)","CPTAC-3\nnon-CN-high","GSE17025\nstage I","expO","GSE24537\n(G3 vs G1)"],fontsize=7.4)
h.xaxis.tick_top(); h.tick_params(length=0)
for i in range(M.shape[0]):
    for j in range(M.shape[1]): h.text(j,i,f"{M[i,j]:.1f}"+("*" if F[i,j]<.05 else ""),ha="center",va="center",fontsize=6.8,color="white" if abs(M[i,j])>2.6 else "black")
for sp in h.spines.values(): sp.set_visible(False)
fig.text(0.02,0.585,"D  Hallmark normalised enrichment score by cohort (* FDR < 0.05)",fontsize=8.5,fontweight="bold")
cax=fig.add_axes([0.83,0.08,0.022,0.22]); cb=fig.colorbar(im,cax=cax); cb.set_label("NES",fontsize=8); cb.ax.tick_params(labelsize=7)
fig.text(0.80,0.46,"Coagulation, EMT and\nangiogenesis: lower in G3\nin TCGA; not consistent\nelsewhere. EMT is\nreversed in CPTAC-3\nand expO.",fontsize=7.2,va="top",color="#333")
plt.savefig("Figure3_new.png",dpi=300); plt.savefig("Figure3_new.pdf"); plt.close(); print("ok")
