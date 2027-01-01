import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family":"Arial","font.size":8,"axes.linewidth":0.8})
# Working data directory, relative to the repository root.
DATA_DIR = "data"
D=DATA_DIR
P=pd.read_csv(D+"/tables_final/protein_effects_allendometrioid.csv")
ph=pd.read_csv(D+"/pdc/phospho_grade_effects.csv"); ph=ph[ph.cohort=="all"]
RED="#b22222"; BLUE="#2c6fa8"
def pfmt(p):
    if p>=0.0095: return f"{p:.3f}" if p<0.1 else f"{p:.2f}"
    e=int(np.floor(np.log10(p))); m=p/10**e; return f"{m:.1f}×10$^{{{e}}}$"
fig,ax=plt.subplots(1,2,figsize=(7.4,3.9),gridspec_kw={"width_ratios":[1.18,1]})
a=ax[0]
names={"Ki-67 (MKI67)":"Ki-67 (MKI67)","ER (ESR1)":"ER (ESR1)","PR (PGR)":"PR (PGR)","L1CAM (n = 89)":"L1CAM (n = 89)","DHRS2 (detected in 32 tumours)":"DHRS2 (n = 32)"}
n=len(P)
for i,r in P.iterrows():
    col=RED if r.effect>0 else BLUE
    a.errorbar(r.effect,i,xerr=1.96*r.se,fmt="o",color=col,capsize=2,ms=4.2,lw=1.1)
    a.text(1.0,i,pfmt(r.p),transform=a.get_yaxis_transform(),fontsize=7.2,va="center",ha="left")
a.text(1.0,-0.95,"P",transform=a.get_yaxis_transform(),fontsize=7.6,ha="left",fontweight="bold")
a.axvline(0,c="k",lw=.7); a.set_yticks(range(n)); a.set_yticklabels([names.get(t,t) for t in P.protein],fontsize=7.6)
a.set_ylim(n-0.4,-1.2); a.set_xlim(-2.0,3.3)
for y in (3.5,7.5):   # group separators: proliferation | hormone | other
    a.axhline(y,color="#bbbbbb",lw=0.6,ls=(0,(3,3)))
a.set_xlabel("G3 vs G1/G2, protein abundance (SD units)",fontsize=8)
a.set_title("A  Protein (94 tumours, 25 G3)",fontsize=9,loc="left",fontweight="bold")
for sp in ("top","right"): a.spines[sp].set_visible(False)
b=ax[1]
want=[("TOP2A","s1247","TOP2A S1247"),("RPS6","s235s236","RPS6 S235/S236"),("EIF4EBP1","s65","4E-BP1 S65"),("FOXO3","s253","FOXO3 S253"),("PGR","s162","PR S162")]
for k,(g,s_,lab) in enumerate(want):
    for kind,col,off,mk in [("raw","#444444",-0.16,"o"),("protein-normalised",RED,0.16,"o")]:
        r=ph[(ph.gene==g)&(ph.site==s_)&(ph.kind==kind)]
        if len(r):
            r=r.iloc[0]; b.errorbar(r.effect,k+off,xerr=[[r.effect-r.lo],[r.hi-r.effect]],fmt=mk,color=col,capsize=2,ms=4,lw=1.1,label=kind if k==0 else None)
b.axvline(0,c="k",lw=.7); b.set_yticks(range(len(want))); b.set_yticklabels([w[2] for w in want],fontsize=7.6); b.invert_yaxis()
b.set_xlabel("G3 vs G1/G2, phosphosite (SD units)",fontsize=8)
b.legend(frameon=False,fontsize=7,loc="upper left",handletextpad=0.2,borderaxespad=0.1)
b.set_title("B  Selected phosphosites",fontsize=9,loc="left",fontweight="bold")
for sp in ("top","right"): b.spines[sp].set_visible(False)
plt.tight_layout(w_pad=1.5); plt.savefig("Figure5_new.png",dpi=300); plt.savefig("Figure5_new.pdf"); print(list(P.protein))
