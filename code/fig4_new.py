import pandas as pd, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon
plt.rcParams.update({"font.family":"Arial","font.size":8.5,"axes.linewidth":0.8})
# Working data directory, relative to the repository root.
DATA_DIR = "data"
T=DATA_DIR + "/tables_final/"
E=pd.read_csv(T+"forest_effects.csv"); P=pd.read_csv(T+"forest_pooled.csv",index_col=0)
outs=["prolif","MKI67","TOP2A","ESR1","PGR","DHRS2","sig690"]
titles={"prolif":"Proliferation score","MKI67":"MKI67 (Ki-67)","TOP2A":"TOP2A","ESR1":"ESR1 (ER)","PGR":"PGR (PR)","DHRS2":"DHRS2","sig690":"690-gene signature"}
rows=["TCGA CN-low","CPTAC-3","GSE17025","expO","GSE24537","TCGA MSI (RSEM)","TCGA POLE (RSEM)"]
lab={"TCGA CN-low":"TCGA CN-low (discovery)","TCGA MSI (RSEM)":"TCGA MSI","TCGA POLE (RSEM)":"TCGA POLE"}
sty={"discovery":("D","#b22222"),"independent":("o","#333333"),"stratum":("s","#9a9a9a")}
fig,axes=plt.subplots(2,4,figsize=(7.4,6.4),sharey=True)
af=axes.ravel()
ny=len(rows)
for ax,y in zip(af,outs):
    for i,r in enumerate(rows):
        d=E[(E.cohort==r)&(E.outcome==y)]
        if len(d):
            d=d.iloc[0]; m,c=sty[d.kind]
            ax.errorbar(d.effect,i,xerr=1.96*d.se,fmt=m,color=c,ms=4.6,capsize=2,lw=1.1,mec=c)
    re,se,I2,k=P.loc[y,"pooled_effect"],P.loc[y,"se"],P.loc[y,"I2"],int(P.loc[y,"k"])
    yy=ny+0.6
    ax.add_patch(Polygon([[re-1.96*se,yy],[re,yy+0.32],[re+1.96*se,yy],[re,yy-0.32]],closed=True,fc="#8b1a1a",ec="none"))
    ax.axvline(0,color="k",lw=0.7)
    ax.set_title(titles[y]+"\n\n",fontsize=9,fontweight="bold",pad=2)
    ax.text(0.5,1.015,f"pooled {re:+.2f} ({re-1.96*se:+.2f} to {re+1.96*se:+.2f})\nI² = {I2:.0f}%",transform=ax.transAxes,ha="center",va="bottom",fontsize=6.8,color="#333",linespacing=1.2)
    ax.set_xlabel("SD units (G3 vs G1/G2)",fontsize=7.5)
    ax.tick_params(labelsize=7.5,length=3)
    for s in ("top","right"): ax.spines[s].set_visible(False)
    ax.grid(axis="x",lw=0.3,alpha=0.4)
ylab=[lab.get(r,r) for r in rows]+["Pooled, validation\ncohorts"]
for ax in (af[0],af[4]):
    ax.set_yticks(list(range(ny))+[ny+0.6]); ax.set_yticklabels(ylab,fontsize=8)
af[0].set_ylim(ny+1.3,-0.6)
# legend panel
lx=af[7]; lx.axis("off")
h=[Line2D([0],[0],marker="D",color="#b22222",ls="-",ms=5,label="TCGA CN-low\n(discovery; not pooled)"),
   Line2D([0],[0],marker="o",color="#333333",ls="-",ms=5,label="Validation cohorts"),
   Line2D([0],[0],marker="s",color="#9a9a9a",ls="-",ms=5,label="TCGA MSI, POLE strata\n(RSEM; not pooled)"),
   Line2D([0],[0],marker="D",color="#8b1a1a",ls="none",ms=7,label="Pooled estimate\n(random effects)")]
lx.legend(handles=h,loc="center left",frameon=False,fontsize=7.6,labelspacing=1.3,handletextpad=0.6,bbox_to_anchor=(-0.02,0.5))
fig.tight_layout(rect=[0,0,1,1],h_pad=3.0,w_pad=0.8)
fig.savefig("Figure4_new.png",dpi=300); fig.savefig("Figure4_new.pdf"); print("ok")
