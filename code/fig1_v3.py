import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch
from matplotlib import font_manager
fam="Arial" if any("Arial"==f.name for f in font_manager.fontManager.ttflist) else "DejaVu Sans"
plt.rcParams["font.family"]=fam
W,H=10.5,7.0
fig=plt.figure(figsize=(W,H)); ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,W); ax.set_ylim(0,H); ax.axis("off")
K="#222222"; G="#EDEDED"; ACC="#1F3A5F"
def box(x,y,w,h,head,body,hfs=10.5,bfs=10,head_h=0.36,fill="white"):
    ax.add_patch(Rectangle((x,y),w,h,fc=fill,ec=K,lw=0.9))
    if head:
        ax.add_patch(Rectangle((x,y+h-head_h),w,head_h,fc=G,ec=K,lw=0.9))
        ax.text(x+0.12,y+h-head_h/2,head,ha="left",va="center",fontsize=hfs,fontweight="bold",color=K)
    if head:
        top=y+h-head_h-0.14
        ax.text(x+0.12,top,body,ha="left",va="top",fontsize=bfs,linespacing=1.4,color=K)
    else:
        ax.text(x+0.12,y+h/2,body,ha="left",va="center",fontsize=bfs,linespacing=1.4,color=K)
def arr(p0,p1,lw=1.0,col=K):
    ax.add_patch(FancyArrowPatch(p0,p1,arrowstyle="-|>",mutation_scale=11,lw=lw,color=col,shrinkA=0,shrinkB=0))
def line(xs,ys,lw=1.0,col=K): ax.plot(xs,ys,color=K,lw=lw,solid_capstyle="butt")
# column titles
ax.text(0.35,6.78,"Discovery",fontsize=12,fontweight="bold",color=ACC,va="center")
ax.text(5.75,6.78,"Validation and extension",fontsize=12,fontweight="bold",color=ACC,va="center")
line([0.35,4.85],[6.62,6.62],0.8,ACC); line([5.75,10.15],[6.62,6.62],0.8,ACC)
# left flow
LX,LW=0.35,4.5
box(LX,5.55,LW,0.85,None,"TCGA-UCEC, PanCancer Atlas\n529 patients")
box(LX,4.3,LW,0.9,None,"CN-low (NSMP-equivalent), endometrioid, G1–G3\n140 patients (7 non-endometrioid excluded)")
box(LX,2.95,LW,1.0,None,"RNA-seq, 3 outlier samples excluded\n136 with stage: 24 G3 vs 112 G1/G2")
box(LX,1.7,LW,0.95,None,"DESeq2 (age + stage adjusted)\n690 DEGs: 312 higher, 378 lower in G3")
for a,b in ((5.55,5.2),(4.3,3.95),(2.95,2.65)): arr((LX+LW/2,a),(LX+LW/2,b))
# robustness side box
box(LX,0.55,LW,0.85,None,"Robustness: outliers, tissue site, stromal content,\ngenomic background, TP53/POLE exclusion, R vs PyDESeq2",bfs=9.2)
arr((LX+LW/2,1.7),(LX+LW/2,1.4))
# right column
RX,RW=5.75,4.4
items=[("Transcriptome (4 cohorts)","GSE17025 (n = 79), expO (n = 82),\nGSE24537 (n = 22), CPTAC-3 RNA-seq (n = 178)"),
       ("Protein and phosphoprotein","CPTAC-3, 94 tumours with RNA-seq"),
       ("Molecular-subtype strata","TCGA CN-low, MSI, POLE (n = 381)"),
       ("Clinical context","Survival (TCGA, CPTAC-3), Ki-67 benchmark,\nfour-cohort meta-analysis")]
ys=[5.2,4.05,2.9,1.75]; hs=[1.2,0.95,0.95,1.05]
for (t,b),y,h in zip(items,ys,hs):
    box(RX,y,RW,h,t,b,hfs=10,bfs=9.6,head_h=0.33)
# connector from DEG box to bracket
line([LX+LW,RX-0.45],[2.18,2.18]); line([RX-0.45,RX-0.45],[2.18,5.8]) 
for y,h in zip(ys,hs):
    arr((RX-0.45,y+h/2),(RX,y+h/2))
# bottom banner
ax.add_patch(Rectangle((RX,0.55),RW,0.85,fc="white",ec=K,lw=0.9,ls=(0,(4,2))))
ax.text(RX+0.12,1.30,"Not replicated or not supported (reported)",fontsize=9.6,fontweight="bold",va="top",color=K)
ax.text(RX+0.12,1.03,"EMT, angiogenesis, coagulation; mTORC1 activity; RBP4;\nprognostic value beyond grade and stage; NSMP-only validation",fontsize=8.8,va="top",linespacing=1.35,color=K)
fig.savefig("Figure1_v3.png",dpi=300); fig.savefig("Figure1_v3.pdf"); print(fam)
