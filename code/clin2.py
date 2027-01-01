import json, urllib.request, numpy as np, pandas as pd, warnings
warnings.filterwarnings("ignore")
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score
# Working data directory, relative to the repository root.
DATA_DIR = "data"
D=DATA_DIR + "/"
def api(path,body=None):
    r=urllib.request.Request("https://www.cbioportal.org/api/"+path,json.dumps(body).encode() if body else None,{"Content-Type":"application/json","Accept":"application/json"}); return json.load(urllib.request.urlopen(r,timeout=300))
genes=["ESR1","PGR","MKI67","L1CAM","CDKN2A","TP53","MLH1","MSH2","MSH6","PMS2","TOP2A"]
gm=api("genes/fetch?geneIdType=HUGO_GENE_SYMBOL&projection=SUMMARY",genes); s2e={g["hugoGeneSymbol"]:g["entrezGeneId"] for g in gm}; e2s={v:k for k,v in s2e.items()}
x=api("molecular-profiles/ucec_tcga_pan_can_atlas_2018_rna_seq_v2_mrna/molecular-data/fetch?projection=SUMMARY",{"sampleListId":"ucec_tcga_pan_can_atlas_2018_all","entrezGeneIds":list(s2e.values())})
E=pd.DataFrame([(r["patientId"],e2s[r["entrezGeneId"]],r["value"]) for r in x],columns=["pid","g","v"]).drop_duplicates(["pid","g"]).pivot(index="pid",columns="g",values="v").astype(float)
cl=pd.read_csv(D+"clinical.csv",index_col=0)
A=np.log2(E+1).join(cl[["SUBTYPE","CANCER_TYPE_DETAILED","GRADE"]],how="inner"); A=A[A.SUBTYPE.notna()]; A["sub"]=A.SUBTYPE.str.replace("UCEC_","")
A["endo"]=(A.CANCER_TYPE_DETAILED=="Uterine Endometrioid Carcinoma")
print("TCGA with subtype:",len(A),A["sub"].value_counts().to_dict(),"| endometrioid:",int(A.endo.sum()),A[A.endo]["sub"].value_counts().to_dict())
A.to_csv(D+"tables_final/clin2_tcga_expression.csv")
sign={"ESR1":+1,"PGR":+1,"MKI67":-1,"L1CAM":-1,"CDKN2A":-1,"TOP2A":-1,"TP53":-1,"MLH1":+1,"MSH2":+1,"MSH6":+1,"PMS2":+1}
def zs(d): return (d-d.mean())/d.std()
def single_auc(d,label):
    out={}
    for g in genes:
        z=zs(d[g]); out[g]=roc_auc_score(label,z*sign[g])
    return out
panels={"P1 ER+PR+Ki-67":["ESR1","PGR","MKI67"],"P2 + L1CAM + p16":["ESR1","PGR","MKI67","L1CAM","CDKN2A"],"P3 + MMR (MLH1,MSH2,MSH6,PMS2)":["ESR1","PGR","MKI67","L1CAM","CDKN2A","MLH1","MSH2","MSH6","PMS2"]}
def cvauc(X,y,reps=20):
    a=[]; 
    for r in range(reps):
        sk=StratifiedKFold(5,shuffle=True,random_state=r); p=np.zeros(len(y))
        for tr,te in sk.split(X,y):
            m=LogisticRegression(C=1.0,max_iter=1000,class_weight="balanced").fit(X[tr],y[tr]); p[te]=m.predict_proba(X[te])[:,1]
        a.append(roc_auc_score(y,p))
    return np.mean(a),np.percentile(a,2.5),np.percentile(a,97.5)
rows=[]
def eval_set(d,name):
    y=(d["sub"]=="CN_LOW").astype(int).values
    print(f"\n=== {name}: n={len(d)}, CN-low {y.sum()} ({y.mean()*100:.0f}%) ===")
    sa=single_auc(d,y); print("single-marker AUC (NSMP-direction oriented):",{k:round(v,2) for k,v in sa.items()})
    for k,v in sa.items(): rows.append(dict(set=name,comparison="CN-low vs all others",model=k,auc=v))
    for other in ["CN_HIGH","MSI","POLE"]:
        dd=d[d["sub"].isin(["CN_LOW",other])]; yy=(dd["sub"]=="CN_LOW").astype(int).values
        sa2=single_auc(dd,yy); print(f"  CN-low vs {other} (n={len(dd)}):",{k:round(v,2) for k,v in sa2.items() if k in ['ESR1','PGR','MKI67','L1CAM','CDKN2A','MLH1','MSH6','PMS2']})
        for k,v in sa2.items(): rows.append(dict(set=name,comparison="CN-low vs "+other,model=k,auc=v))
    for pn,gs in panels.items():
        X=np.column_stack([zs(d[g]).values*sign[g] for g in gs]); m,lo,hi=cvauc(X,y)
        # enrichment: prevalence of CN-low in top quartile of CV-predicted prob
        sk=StratifiedKFold(5,shuffle=True,random_state=1); p=np.zeros(len(y))
        for tr,te in sk.split(X,y): p[te]=LogisticRegression(C=1.0,max_iter=1000,class_weight="balanced").fit(X[tr],y[tr]).predict_proba(X[te])[:,1]
        top=p>=np.quantile(p,0.75); ppv=y[top].mean()
        print(f"  {pn:34s} CV-AUC {m:.2f} ({lo:.2f}-{hi:.2f}); CN-low prevalence in top quartile {ppv*100:.0f}% (overall {y.mean()*100:.0f}%)")
        rows.append(dict(set=name,comparison="CN-low vs all others",model=pn,auc=m,lo=lo,hi=hi,ppv_top_quartile=ppv,prevalence=y.mean()))
        for other in ["CN_HIGH","MSI","POLE"]:
            dd=d[d["sub"].isin(["CN_LOW",other])]; yy=(dd["sub"]=="CN_LOW").astype(int).values
            Xo=np.column_stack([zs(dd[g]).values*sign[g] for g in gs]); mo,_,_=cvauc(Xo,yy,reps=10); rows.append(dict(set=name,comparison="CN-low vs "+other,model=pn,auc=mo))
            print(f"      vs {other}: CV-AUC {mo:.2f}")
eval_set(A,"TCGA all histologies"); eval_set(A[A.endo],"TCGA endometrioid")
pd.DataFrame(rows).to_csv(D+"tables_final/clin2_nsmp_proxy_tcga.csv",index=False)
