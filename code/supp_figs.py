import numpy as np, pandas as pd, matplotlib, warnings
warnings.filterwarnings("ignore")
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
from lifelines import KaplanMeierFitter
from lifelines.statistics import logrank_test
from lifelines.plotting import add_at_risk_counts
plt.rcParams.update({"font.family":"Arial","font.size":8,"axes.linewidth":0.8})
# Working data directory, relative to the repository root.
DATA_DIR = "data"
D=DATA_DIR + "/"
RED="#b22222"; BLUE="#2c6fa8"; GREY="#8c8c8c"; LG="#c9d6e4"
def clean(ax):
    for s in ("top","right"): ax.spines[s].set_visible(False)
def save(fig,name): fig.savefig("supp/"+name+".png",dpi=300); fig.savefig("supp/"+name+".pdf"); plt.close(fig); print("saved",name)
nm=pd.read_csv(D+"gene_names.csv",index_col=0).gene_name
L=pd.read_csv(D+"log2_norm_final_stage.csv",index_col=0)      # genes x samples
meta=pd.read_csv(D+"R_tcga_meta.csv",index_col=0).loc[L.columns]
grade=meta.group.map(lambda x:"G3" if x in ("high","G3",1,"1") else "G1/G2"); 
print(meta.group.value_counts().to_dict())
# ---- S1 PCA
v=L.var(axis=1).sort_values(ascending=False).index[:2000]; X=L.loc[v].T; X=X-X.mean(); U,S,Vt=np.linalg.svd(X.values,full_matrices=False); pcs=U*S; ve=S**2/np.sum(S**2)*100
tss=pd.Series([c.split("-")[1] for c in L.columns],index=L.columns); vc=tss.value_counts(); site=tss.where(tss.map(vc)>=8,"other")
fig,ax=plt.subplots(1,3,figsize=(7.4,2.8))
def sc(a,i,j,c,lab=None):
    for g,col in (("G1/G2",LG),("G3",RED)):
        m=(grade==g).values; a.scatter(pcs[m,i],pcs[m,j],s=9,c=col,lw=0.2,ec="k",label=g)
    a.set_xlabel(f"PC{i+1} ({ve[i]:.1f}%)"); a.set_ylabel(f"PC{j+1} ({ve[j]:.1f}%)"); clean(a)
sc(ax[0],0,1,None); ax[0].legend(frameon=False,fontsize=7,loc="best",handletextpad=0.2); ax[0].set_title("A  Grade, PC1 vs PC2",fontsize=8.5,loc="left",fontweight="bold")
sc(ax[1],1,3,None); ax[1].set_title("B  Grade, PC2 vs PC4",fontsize=8.5,loc="left",fontweight="bold")
cols=plt.cm.tab20(np.linspace(0,1,site.nunique()))
for k,(s_,c) in enumerate(zip(sorted(site.unique()),cols)):
    m=(site==s_).values; ax[2].scatter(pcs[m,0],pcs[m,1],s=9,color=c,lw=0.2,ec="k",label=s_)
ax[2].set_xlabel(f"PC1 ({ve[0]:.1f}%)"); ax[2].set_ylabel(f"PC2 ({ve[1]:.1f}%)"); clean(ax[2]); ax[2].set_title("C  Tissue source site",fontsize=8.5,loc="left",fontweight="bold")
ax[2].legend(frameon=False,fontsize=5.5,ncol=2,handletextpad=0.1,columnspacing=0.5,loc="best")
fig.tight_layout(); save(fig,"Supplementary_Fig_S1_PCA")
# ---- S2 KM
A=pd.read_csv(D+"tables_final/clin1_analysis_data.csv",index_col=0)
fig,ax=plt.subplots(2,2,figsize=(7.4,6.0))
for r,(coh,lab) in enumerate((("TCGA","TCGA CN-low"),("CPTAC","CPTAC-3 non-CN-high"))):
    d=A[A.cohort==coh]
    for c,(dur,ev,nm_) in enumerate((("PFS_t","PFS_e","Progression-free survival"),("OS_t","OS_e","Overall survival"))):
        a=ax[r,c]; x=d[[dur,ev,"g3"]].dropna(); kms=[]
        for g,col,name in ((0,BLUE,"G1/G2"),(1,RED,"G3")):
            m=x.g3==g; k=KaplanMeierFitter().fit(x.loc[m,dur],x.loc[m,ev],label=f"{name} (n = {int(m.sum())}, events {int(x.loc[m,ev].sum())})"); k.plot_survival_function(ax=a,ci_show=False,color=col,lw=1.4,show_censors=True,censor_styles={"ms":3,"marker":"|"}); kms.append(k)
        p=logrank_test(x.loc[x.g3==0,dur],x.loc[x.g3==1,dur],x.loc[x.g3==0,ev],x.loc[x.g3==1,ev]).p_value
        a.set_title(f"{lab}: {nm_}",fontsize=8,loc="left",fontweight="bold"); a.set_xlabel("Months"); a.set_ylabel("Survival probability"); a.set_ylim(0,1.02); clean(a)
        a.text(0.97,0.08,f"log-rank P = {p:.3f}",transform=a.transAxes,ha="right",fontsize=7.5); a.legend(frameon=False,fontsize=6.8,loc="lower left")
fig.tight_layout(); save(fig,"Supplementary_Fig_S2_KaplanMeier")
# ---- S3 stroma
S3=pd.read_csv(D+"stroma_ssgsea.csv",index_col=0); g3=S3.group.astype(str).str.lower().isin(["high","g3","1","1.0"])
fig,ax=plt.subplots(1,5,figsize=(7.4,2.6),gridspec_kw={"width_ratios":[1,1,1,1,1.25]})
for a,(c,t) in zip(ax[:4],(("marker_proxy","Marker score"),("PanglaoDB","PanglaoDB ssGSEA"),("Azimuth","Azimuth ssGSEA"),("ESTIMATE","ESTIMATE (subset)"))):
    x=S3[c]; d0=x[~g3].dropna(); d1=x[g3].dropna(); p=stats.mannwhitneyu(d0,d1).pvalue
    bp=a.boxplot([d0,d1],widths=0.55,patch_artist=True,showfliers=False,medianprops=dict(color="k"))
    for b,col in zip(bp["boxes"],(LG,RED)): b.set_facecolor(col); b.set_alpha(0.85)
    for i,dd in enumerate((d0,d1),1): a.scatter(np.random.default_rng(1).normal(i,0.07,len(dd)),dd,s=4,c="k",alpha=0.35,lw=0)
    a.set_xticks([1,2]); a.set_xticklabels([f"G1/G2\n(n={len(d0)})",f"G3\n(n={len(d1)})"],fontsize=7); a.set_title(f"{t}\nP = {p:.2g}",fontsize=7.6,fontweight="bold"); clean(a)
x=S3[["marker_proxy","ESTIMATE"]].dropna(); rho=stats.spearmanr(x.marker_proxy,x.ESTIMATE)[0]; a=ax[4]
a.scatter(x.marker_proxy,x.ESTIMATE,s=8,c=[RED if g else GREY for g in g3.loc[x.index]],lw=0); a.set_xlabel("Marker score"); a.set_ylabel("ESTIMATE stromal score"); a.text(0.05,0.92,f"ρ = {rho:.2f}, n = {len(x)}",transform=a.transAxes,fontsize=7.5); clean(a)
fig.tight_layout(); save(fig,"Supplementary_Fig_S3_Stroma")
# ---- S4 ETV5
sym=nm.reindex(L.index); e=L.loc[sym[sym=="ETV5"].index[0]]; dh=L.loc[sym[sym=="DHRS2"].index[0]]
C=pd.read_csv(D+"cptac_counts.csv",index_col=0); cn=pd.read_csv(D+"cptac_gene_names.csv",index_col=0).gene_name; cpm=np.log2(C.div(C.sum(),axis=1)*1e6+1)
def pick(g):
    i=cn[cn==g].index; i=[k for k in i if k in cpm.index]; return cpm.loc[i].mean(axis=1).iloc[0] if False else cpm.loc[max(i,key=lambda k:cpm.loc[k].mean())]
cs=pd.read_csv(D+"cptac_survival_table.csv",index_col=0); cs=cs[cs.sub4!="CNH"]
ce=pick("ETV5").reindex(cs.index); cd=pick("DHRS2").reindex(cs.index)
fig,ax=plt.subplots(2,2,figsize=(7.2,5.4))
def box(a,val,g,t):
    d0=val[g==0].dropna(); d1=val[g==1].dropna(); p=stats.mannwhitneyu(d0,d1).pvalue
    bp=a.boxplot([d0,d1],widths=0.55,patch_artist=True,showfliers=False,medianprops=dict(color="k"))
    for b,col in zip(bp["boxes"],(LG,RED)): b.set_facecolor(col)
    for i,dd in enumerate((d0,d1),1): a.scatter(np.random.default_rng(2).normal(i,0.07,len(dd)),dd,s=4,c="k",alpha=0.35,lw=0)
    a.set_xticks([1,2]); a.set_xticklabels([f"G1/G2 (n={len(d0)})",f"G3 (n={len(d1)})"],fontsize=7); a.set_ylabel("ETV5, log2 expression"); a.set_title(f"{t} (P = {p:.2g})",fontsize=8.5,loc="left",fontweight="bold"); clean(a)
def scat(a,x,y,g,t):
    d=pd.DataFrame({"x":x,"y":y,"g":g}).dropna(); rx=d.x-d.groupby("g").x.transform("mean"); ry=d.y-d.groupby("g").y.transform("mean"); rho,p=stats.spearmanr(rx,ry)
    a.scatter(rx,ry,s=8,c=[RED if k else GREY for k in d.g],lw=0); a.set_xlabel("ETV5 (grade effect removed)"); a.set_ylabel("DHRS2 (grade effect removed)"); a.set_title(t,fontsize=8.5,loc="left",fontweight="bold"); a.text(0.05,0.92,f"ρ = {rho:.2f}, P = {p:.2g}",transform=a.transAxes,fontsize=7.5); clean(a)
g_t=grade.map({"G1/G2":0,"G3":1})
box(ax[0,0],e,g_t,"A  TCGA CN-low"); box(ax[0,1],ce,cs.g3,"B  CPTAC-3 non-CN-high")
scat(ax[1,0],e,dh,g_t,"C  TCGA CN-low"); scat(ax[1,1],ce,cd,cs.g3,"D  CPTAC-3 non-CN-high")
fig.tight_layout(); save(fig,"Supplementary_Fig_S4_ETV5")
# ---- S5 ordinal trend
def ord_fig(cohort_file,label,name):
    s=pd.read_csv(D+"tables_final/"+cohort_file,index_col=0); return s
T=pd.read_csv(D+"tables_final/scores_TCGA_CN-low.csv",index_col=0); Cc=pd.read_csv(D+"tables_final/scores_CPTAC-3_non-CN-high.csv",index_col=0)
meas=[("prolif","Proliferation"),("MKI67","MKI67"),("ESR1","ESR1"),("PGR","PGR"),("DHRS2","DHRS2"),("sig690","690-gene signature")]
fig,ax=plt.subplots(2,6,figsize=(7.4,4.4),sharex=False)
for r,(dd,lab) in enumerate(((T,"TCGA CN-low"),(Cc,"CPTAC-3 non-CN-high"))):
    gr=dd["grade"].astype(str).str.extract(r"(\d)")[0].astype(float)
    for c,(k,t) in enumerate(meas):
        a=ax[r,c]; z=(dd[k]-dd[k].mean())/dd[k].std(); data=[z[gr==i].dropna() for i in (1,2,3)]
        bp=a.boxplot(data,widths=0.6,patch_artist=True,showfliers=False,medianprops=dict(color="k"))
        for b,col in zip(bp["boxes"],(LG,"#9fb7cf",RED)): b.set_facecolor(col)
        a.set_xticks([1,2,3]); a.set_xticklabels(["G1","G2","G3"],fontsize=7); a.tick_params(labelsize=7)
        if r==0: a.set_title(t,fontsize=7.6,fontweight="bold")
        if c==0: a.set_ylabel(f"{lab}\nz-score",fontsize=7.5)
        clean(a)
fig.tight_layout(); save(fig,"Supplementary_Fig_S5_OrdinalGrade")
