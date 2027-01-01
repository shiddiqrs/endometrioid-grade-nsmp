import json, numpy as np, pandas as pd, warnings
warnings.filterwarnings("ignore")
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
# Working data directory, relative to the repository root.
DATA_DIR = "data"
D=DATA_DIR + "/"
genes=["ESR1","PGR","MKI67","L1CAM","CDKN2A","MLH1","MSH2","MSH6","PMS2"]
sign={"ESR1":+1,"PGR":+1,"MKI67":-1,"L1CAM":-1,"CDKN2A":-1,"MLH1":+1,"MSH2":+1,"MSH6":+1,"PMS2":+1}
A=pd.read_csv(D+"tables_final/clin2_tcga_expression.csv",index_col=0); A=A[A.endo]
zs=lambda d:(d-d.mean())/d.std()
panels={"P1 ER+PR+Ki-67":["ESR1","PGR","MKI67"],"P2 + L1CAM + p16":["ESR1","PGR","MKI67","L1CAM","CDKN2A"],"P3 + MMR":genes}
# CPTAC RNA
C=pd.read_csv(D+"cptac_counts.csv",index_col=0); cn=pd.read_csv(D+"cptac_gene_names.csv",index_col=0).gene_name
cpm=np.log2(C.div(C.sum(),axis=0 if False else 1)*1e6+1) if False else np.log2(C.div(C.sum(),axis=1)*1e6+1)
cpm["sym"]=cn.reindex(cpm.index).values; cpm=cpm.dropna(subset=["sym"]); cpm["_m"]=cpm.drop(columns="sym").mean(axis=1); cpm=cpm.sort_values("_m",ascending=False).drop_duplicates("sym").set_index("sym").drop(columns="_m")
R=cpm.loc[[g for g in genes if g in cpm.index]].T
cs=pd.read_csv(D+"cptac_survival_table.csv",index_col=0)   # has sub4 for 230
R=R.join(cs[["sub4"]],how="inner"); R["nsmp"]=(R.sub4=="NSMP").astype(int)
print("CPTAC RNA n",len(R),R.sub4.value_counts().to_dict())
# CPTAC protein
q=json.load(open(D+"pdc/PDC000125_log2_ratio.json"))["data"]["quantDataMatrix"]
P=pd.DataFrame(q[1:],columns=q[0]).set_index("Gene/Aliquot").apply(pd.to_numeric,errors="coerce"); P.columns=[c.split(":")[-1] for c in P.columns]
mp=json.load(open(D+"pdc/pdc_case_sample_aliquot.json"))["data"]["paginatedCasesSamplesAliquots"]["casesSamplesAliquots"]
al={a["aliquot_submitter_id"]:(r["case_submitter_id"],s["sample_type"]) for r in mp for s in r["samples"] for a in s["aliquots"]}
info=pd.DataFrame([(c,*al.get(c,(None,None))) for c in P.columns],columns=["aliquot","case","stype"]).set_index("aliquot")
Tm=P.loc[:,info.index[info.stype=="Primary Tumor"]]; Tm.columns=info.loc[Tm.columns,"case"]; Tm=Tm.T.groupby(level=0).mean().T
print("protein genes present:",{g:(g in Tm.index) for g in genes+["TP53"]})
Pr=Tm.loc[[g for g in genes if g in Tm.index]].T.join(cs[["sub4"]],how="inner"); Pr["nsmp"]=(Pr.sub4=="NSMP").astype(int)
print("CPTAC protein n",len(Pr),Pr.sub4.value_counts().to_dict(),"missing per gene:",Pr[[g for g in genes if g in Pr]].isna().sum().to_dict())
def fit_pred(gs,test):
    gs=[g for g in gs if g in test.columns and test[g].notna().sum()>20]
    Xtr=np.column_stack([zs(A[g]).values*sign[g] for g in gs]); ytr=(A["sub"]=="CN_LOW").astype(int).values
    m=LogisticRegression(C=1.0,max_iter=1000,class_weight="balanced").fit(Xtr,ytr)
    Xte=np.column_stack([zs(test[g]).fillna(0).values*sign[g] for g in gs]); return m.predict_proba(Xte)[:,1],gs
rng=np.random.default_rng(1)
def boot(y,p,n=1000):
    a=[]; 
    for _ in range(n):
        i=rng.integers(0,len(y),len(y)); 
        if y[i].min()==y[i].max(): continue
        a.append(roc_auc_score(y[i],p[i]))
    return np.percentile(a,[2.5,97.5])
rows=[]
for name,test in (("CPTAC-3 RNA (n=%d)"%len(R),R),("CPTAC-3 protein (n=%d)"%len(Pr),Pr)):
    print("\n==",name,"| NSMP-like vs all others; trained in TCGA endometrioid RNA z-scores")
    y=test.nsmp.values
    for pn,gs in panels.items():
        p,used=fit_pred(gs,test); a=roc_auc_score(y,p); lo,hi=boot(y,p)
        top=p>=np.quantile(p,0.75); ppv=y[top].mean()
        line=f"  {pn:18s} (genes {len(used)}) AUC {a:.2f} ({lo:.2f}-{hi:.2f}); NSMP-like in top quartile {ppv*100:.0f}% (overall {y.mean()*100:.0f}%)"
        out=dict(set=name,panel=pn,genes=",".join(used),auc=a,lo=lo,hi=hi,ppv_top=ppv,prev=y.mean())
        for lab,grp in (("CNH",["CNH"]),("hyper",["hyper"])):
            m=test.sub4.isin(["NSMP"]+grp).values
            if test.loc[m,"nsmp"].sum()>3 and (1-test.loc[m,"nsmp"]).sum()>3:
                aa=roc_auc_score(test.nsmp.values[m],p[m]); line+=f"; vs {lab} {aa:.2f} (n={m.sum()})"; out["auc_vs_"+lab]=aa
        print(line); rows.append(out)
    for g in genes:
        if g in test.columns:
            print(f"    single {g}: AUC {roc_auc_score(y,zs(test[g]).fillna(0)*sign[g]):.2f}",end=";")
    print()
pd.DataFrame(rows).to_csv(D+"tables_final/clin2_nsmp_proxy_cptac.csv",index=False)
