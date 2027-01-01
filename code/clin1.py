import numpy as np, pandas as pd, warnings
warnings.filterwarnings("ignore")
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import logrank_test
# Working data directory, relative to the repository root.
DATA_DIR = "data"
D=DATA_DIR + "/"
# TCGA CN-low
t=pd.read_csv(D+"tables_final/scores_TCGA_CN-low.csv",index_col=0); sv=pd.read_csv(D+"survival_cohortA.csv",index_col=0)
T=t.join(sv[["OS_t","OS_e","PFS_t","PFS_e","age"]],how="inner"); T["adv"]=t["adv"] if "adv" in t else sv["adv"]; T["cohort"]="TCGA"
# CPTAC non-CN-high
c=pd.read_csv(D+"tables_final/scores_CPTAC-3_non-CN-high.csv",index_col=0); cs=pd.read_csv(D+"cptac_survival_table.csv",index_col=0)
C=c.join(cs[["OS_t","OS_e","PFS_t","PFS_e","age"]],how="inner"); C["cohort"]="CPTAC"
for d in (T,C):
    d["ERPR"]=-(d.ESR1+d.PGR)/2; d["ERPR"]=(d.ERPR-d.ERPR.mean())/d.ERPR.std()   # higher = lower ER/PR signalling
    d["Ki67"]=(d.MKI67-d.MKI67.mean())/d.MKI67.std(); d["age_z"]=(d.age-d.age.mean())/d.age.std()
    d["lowERPR"]=(d.ERPR>d.ERPR.median()).astype(float)
    d["highrisk"]=((d.g3==1)|(d.lowERPR==1)).astype(float)
    d["g3"]=d.g3.astype(float)
print("TCGA n",len(T),"events PFS/OS",T.PFS_e.sum(),T.OS_e.sum(),"| G3",int(T.g3.sum()),"highrisk",int(T.highrisk.sum()))
print("CPTAC n",len(C),"events PFS/OS",C.PFS_e.sum(),C.OS_e.sum(),"| G3",int(C.g3.sum()),"highrisk",int(C.highrisk.sum()))
def cox(d,dur,ev,terms,strata=None):
    cols=[dur,ev]+terms+([strata] if strata else []); x=d[cols].dropna()
    x=x[x[dur]>0]
    try:
        m=CoxPHFitter(penalizer=0.01).fit(x,dur,ev,strata=[strata] if strata else None)
        return m.summary.loc[terms,["exp(coef)","exp(coef) lower 95%","exp(coef) upper 95%","p"]], len(x), int(x[ev].sum())
    except Exception as e: return None,len(x),str(e)[:60]
rows=[]
def run(name,d,strata=None):
    for ep,(dur,ev) in {"PFS":("PFS_t","PFS_e"),"OS":("OS_t","OS_e")}.items():
        for lab,terms in [("G3",["g3"]),("Low ER/PR (per SD)",["ERPR"]),("Ki-67 (per SD)",["Ki67"]),("High-risk class (G3 or low ER/PR)",["highrisk"]),("G3 + low ER/PR mutually adj",["g3","ERPR"])]:
            for adj in (False,True):
                tt=terms+(["age_z","adv"] if adj else [])
                r,n,e=cox(d,dur,ev,tt,strata)
                if r is None: continue
                for term in terms:
                    s=r.loc[term]; rows.append(dict(cohort=name,endpoint=ep,model=lab,adjusted="age+stage" if adj else "none",term=term,n=n,events=e,HR=s.iloc[0],lo=s.iloc[1],hi=s.iloc[2],p=s.iloc[3]))
run("TCGA CN-low",T); run("CPTAC-3 non-CN-high",C)
P=pd.concat([T,C]); run("Pooled (stratified)",P,strata="cohort")
R=pd.DataFrame(rows); R.to_csv(D+"tables_final/clin1_prognosis_within_nsmp.csv",index=False)
pd.set_option("display.width",220)
sel=R[(R.adjusted=="age+stage")&(R.model.isin(["G3","Low ER/PR (per SD)","Ki-67 (per SD)","High-risk class (G3 or low ER/PR)"]))]
for _,r in sel.iterrows(): print(f"{r.cohort:22s}{r.endpoint:4s}{r.model:36s} n={r.n} ev={r.events} HR {r.HR:.2f} ({r.lo:.2f}-{r.hi:.2f}) p={r.p:.3f}")
print("\nMutual adjustment (G3 + lowER/PR) pooled:"); 
for _,r in R[(R.cohort=="Pooled (stratified)")&(R.model=="G3 + low ER/PR mutually adj")&(R.adjusted=="age+stage")].iterrows(): print(f"  {r.endpoint} {r.term}: HR {r.HR:.2f} ({r.lo:.2f}-{r.hi:.2f}) p={r.p:.3f}")
# logrank risk class
for nm,d in (("TCGA",T),("CPTAC",C)):
    for ep,(dur,ev) in {"PFS":("PFS_t","PFS_e"),"OS":("OS_t","OS_e")}.items():
        x=d[[dur,ev,"highrisk"]].dropna(); a=x[x.highrisk==1]; b=x[x.highrisk==0]
        print(nm,ep,"highrisk n/ev",len(a),int(a[ev].sum()),"lowrisk n/ev",len(b),int(b[ev].sum()),"logrank p=%.3f"%logrank_test(a[dur],b[dur],a[ev],b[ev]).p_value)
P.to_csv(D+"tables_final/clin1_analysis_data.csv")
