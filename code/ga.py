import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch
plt.rcParams.update({"font.family":"Arial","axes.linewidth":0.7})
# Working data directory, relative to the repository root.
DATA_DIR = "data"
D=DATA_DIR + "/"
RED="#b22222"; BLUE="#2c6fa8"; K="#222222"; ACC="#1F3A5F"; G="#EDEDED"
nm=pd.read_csv(D+"gene_names.csv",index_col=0).gene_name
T=pd.read_csv(D+"R_deseq2_tcga_stage.csv",index_col=0); T["g"]=nm.reindex(T.index).values; T=T.dropna(subset=["padj","lfc_shrunk"])
P=pd.read_csv(D+"tables_final/forest_pooled.csv",index_col=0)
W,H=7.6,4.3
fig=plt.figure(figsize=(W,H)); bg=fig.add_axes([0,0,1,1]); bg.set_xlim(0,W); bg.set_ylim(0,H); bg.axis("off")
def box(x,y,w,h,head):
    bg.add_patch(Rectangle((x,y),w,h,fc="white",ec=K,lw=0.8)); bg.add_patch(Rectangle((x,y+h-0.3),w,0.3,fc=G,ec=K,lw=0.8))
    bg.text(x+0.08,y+h-0.15,head,fontsize=8.6,fontweight="bold",va="center",ha="left",color=K)
def arr(x0,x1,y):
    bg.add_patch(FancyArrowPatch((x0,y),(x1,y),arrowstyle="-|>",mutation_scale=10,lw=1.3,color=K))
bg.text(0.15,H-0.2,"Analysis code and processed tables for a TCGA/CPTAC study of endometrioid endometrial carcinoma grade",fontsize=8.5,fontweight="bold",color=ACC,va="center")
bg.plot([0.15,W-0.15],[H-0.42,H-0.42],color=ACC,lw=0.8)
# panels
y0,h=0.95,2.8; w=2.3
x1,x2,x3=0.15,2.65,5.15
box(x1,y0,w,h,"1  Discovery"); box(x2,y0,w,h,"2  Reproduced"); box(x3,y0,w,h,"3  Within NSMP-type tumours")
arr(x1+w+0.02,x2-0.02,y0+h/2); arr(x2+w+0.02,x3-0.02,y0+h/2)
# panel 1: volcano of real data
ax=fig.add_axes([(x1+0.45)/W,(y0+0.98)/H,(w-0.6)/W,1.05/H])
x,y=T.lfc_shrunk,-np.log10(T.padj.clip(lower=1e-300)); s=(T.padj<.05)&(T.lfc_shrunk.abs()>.58)
ax.scatter(x[~s],y[~s],s=1.2,c="#cfcfcf",lw=0,rasterized=True); ax.scatter(x[s&(x>0)],y[s&(x>0)],s=2,c=RED,lw=0); ax.scatter(x[s&(x<0)],y[s&(x<0)],s=2,c=BLUE,lw=0)
if "DHRS2" in set(T.g): r=T[T.g=="DHRS2"].iloc[0]; ax.annotate("DHRS2",(r.lfc_shrunk,-np.log10(max(r.padj,1e-300))),xytext=(-28,-2),textcoords="offset points",fontsize=6.3,style="italic")
ax.set_xlabel("log2 fold change (G3 vs G1/G2)",fontsize=6.0,labelpad=1); ax.set_ylabel("−log10 adj. P",fontsize=6.3); ax.tick_params(labelsize=5.8,length=2)
for sp in ("top","right"): ax.spines[sp].set_visible(False)
bg.text(x1+0.1,y0+h-0.42,"TCGA CN-low (NSMP-equivalent)",fontsize=6.6,va="center"); 
bg.text(x1+0.1,y0+0.3,"24 G3 vs 112 G1/G2: 690 genes\n(312 up, 378 down)",fontsize=6.8,va="center",linespacing=1.3)
# panel 2: pooled effects
ax=fig.add_axes([(x2+0.68)/W,(y0+0.98)/H,(w-0.85)/W,1.05/H])
names={"prolif":"Proliferation","MKI67":"Ki-67 (MKI67)","ESR1":"ER (ESR1)","PGR":"PR (PGR)"}
vals=[(names[k],P.loc[k,"pooled_effect"],P.loc[k,"se"]) for k in names]
for i,(n,v,se) in enumerate(vals):
    ax.errorbar(v,i,xerr=1.96*se,fmt="o",color=RED if v>0 else BLUE,ms=3.6,capsize=1.5,lw=1)
ax.axvline(0,color="k",lw=0.6); ax.set_yticks(range(len(vals))); ax.set_yticklabels([v[0] for v in vals],fontsize=6.4); ax.invert_yaxis(); ax.set_xlim(-1.6,1.6)
ax.set_xlabel("G3 effect, SD units (validation)",fontsize=6.0,labelpad=1); ax.tick_params(labelsize=5.8,length=2)
for sp in ("top","right"): ax.spines[sp].set_visible(False)
bg.text(x2+0.1,y0+h-0.42,"4 cohorts + protein level",fontsize=6.6,va="center")
bg.text(x2+0.1,y0+0.3,"Also across CN-low, MSI and POLE tumours\n(heterogeneity I² = 0%)",fontsize=6.4,va="center",linespacing=1.3)
# panel 3: callouts
def callout(y,big,small):
    bg.text(x3+0.12,y,big,fontsize=10.5,fontweight="bold",color=ACC,va="center"); bg.text(x3+0.12,y-0.27,small,fontsize=6.4,va="center",linespacing=1.25)
callout(y0+h-0.78,"HR 2.31","Grade 3, overall survival (95% CI 1.08–4.96);\ndirection consistent, few events")
callout(y0+h-1.55,"AUC 0.74–0.80","ER + PR + Ki-67 enrich NSMP-type tumours\n(37–42% → 64–75% in top quartile)")
bg.text(x3+0.12,y0+0.42,"Poor separation from MSI and POLE:\nno replacement for POLE, MMR, p53 testing",fontsize=6.3,color="#8a1c1c",va="center",linespacing=1.3,fontweight="bold")
# bottom strip
bg.add_patch(Rectangle((0.15,0.2),W-0.3,0.45,fc="white",ec="#8a1c1c",lw=0.9,ls=(0,(4,2))))
bg.text(0.27,0.425,"Not replicated: EMT, angiogenesis, mTORC1 activity, RBP4.  DHRS2 is the most consistent gene but marks grade, not outcome.  Exploratory; public data.",fontsize=6.6,va="center",color="#8a1c1c")
fig.savefig("Graphical_abstract.png",dpi=300); fig.savefig("Graphical_abstract.pdf"); print("ok")
