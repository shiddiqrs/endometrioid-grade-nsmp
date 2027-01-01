import os, sys, numpy as np, pandas as pd
D = sys.argv[1]; O = D + "/R_models"; os.makedirs(O, exist_ok=True)
counts = pd.read_csv(D + "/counts_matrix.csv", index_col=0); names = pd.read_csv(D + "/gene_names.csv", index_col=0)
base = pd.read_csv(D + "/meta_used.csv", index_col=0)[["group", "AGE", "TISSUE_SOURCE_SITE_CODE"]].join(pd.read_csv(D + "/stage_gdc.csv", index_col=0)[["stage3"]])
ex3 = ["TCGA-D1-A168", "TCGA-FI-A2CX", "TCGA-AX-A3FV"]; ex9 = pd.read_csv(D + "/outliers.csv", header=None)[0].str.strip().tolist(); exS = pd.read_csv(D + "/surrogate_excl.csv", header=None)[0].str.strip().tolist()
strm = pd.read_csv(D + "/stroma_score.csv", index_col=0)["stroma"]; strP = pd.read_csv(D + "/stroma_score_P.csv", index_col=0)["stroma"]; strA = pd.read_csv(D + "/stroma_score_A.csv", index_col=0)["stroma"]
def write(tag, cnt, meta, design):
    pc = names[names.gene_type == "protein_coding"].index; k = cnt.loc[cnt.index.isin(pc)]
    fr = pd.DataFrame({g: (k.loc[:, meta.group == g] >= 10).mean(axis=1) for g in ["high", "low"]}); k = k[fr.max(axis=1) >= .5]
    k.to_csv(f"{O}/{tag}_counts.csv"); meta.to_csv(f"{O}/{tag}_meta.csv"); print(f"{tag}: genes {k.shape[0]}, n={k.shape[1]} ({(meta.group=='high').sum()} G3), design {design}"); return (tag, design)
def tcga(drop, need_stage=True):
    m = base.drop(index=[d for d in drop if d in base.index]).copy()
    if need_stage: m = m.dropna(subset=["stage3"]); m["adv"] = (m.stage3 == "II-IV").astype(int)
    m["age_z"] = (m.AGE - m.AGE.mean()) / m.AGE.std(); return m
models = []
m = tcga(ex3, need_stage=False); models.append(write("ageonly", counts[m.index], m[["group", "age_z"]], "~ age_z + group"))
m = tcga(ex9); models.append(write("sens9", counts[m.index], m[["group", "age_z", "adv"]], "~ age_z + adv + group"))
m = tcga(exS); models.append(write("surrogate", counts[m.index], m[["group", "age_z", "adv"]], "~ age_z + adv + group"))
m = tcga(ex3); nS = m.TISSUE_SOURCE_SITE_CODE.value_counts(); m["site"] = np.where(m.TISSUE_SOURCE_SITE_CODE.map(nS) >= 8, m.TISSUE_SOURCE_SITE_CODE, "other"); models.append(write("batchA", counts[m.index], m[["group", "age_z", "adv", "site"]], "~ age_z + adv + site + group"))
m = tcga(ex3); m = m[~m.TISSUE_SOURCE_SITE_CODE.isin(["AJ", "EO"])].copy(); m["age_z"] = (m.AGE - m.AGE.mean()) / m.AGE.std(); nS = m.TISSUE_SOURCE_SITE_CODE.value_counts(); m["site"] = np.where(m.TISSUE_SOURCE_SITE_CODE.map(nS) >= 8, m.TISSUE_SOURCE_SITE_CODE, "other"); models.append(write("batchB", counts[m.index], m[["group", "age_z", "adv", "site"]], "~ age_z + adv + site + group"))
for tag, s_ in [("stroma_proxy", strm), ("stroma_panglao", strP), ("stroma_azimuth", strA)]:
    m = tcga(ex3); m["stroma_z"] = ((s_ - s_.loc[m.index].mean()) / s_.loc[m.index].std()).loc[m.index]; models.append(write(tag, counts[m.index], m[["group", "age_z", "adv", "stroma_z"]], "~ age_z + adv + stroma_z + group"))
# CPTAC models
C = pd.read_csv(D + "/cptac_counts.csv", index_col=0); cn = pd.read_csv(D + "/cptac_gene_names.csv", index_col=0); M = pd.read_csv(D + "/cptac_meta.csv", index_col=0); M["adv"] = (M.stage_grp == "II-IV").astype(float).where(M.stage_grp.notna())
def write_c(tag, meta, design):
    pc = cn[cn.gene_type == "protein_coding"].index; k = C[meta.index]; k = k.loc[k.index.isin(pc)]; fr = pd.DataFrame({g: (k.loc[:, meta.group == g] >= 10).mean(axis=1) for g in ["high", "low"]}); k = k[fr.max(axis=1) >= .5]
    k.to_csv(f"{O}/{tag}_counts.csv"); meta.to_csv(f"{O}/{tag}_meta.csv"); print(f"{tag}: genes {k.shape[0]}, n={k.shape[1]} ({(meta.group=='high').sum()} G3), design {design}"); return (tag, design)
A2 = M[M.sub4.isin(["NSMP", "hyper", "amb"])].copy(); models.append(write_c("cptac_A2", A2[["group", "sub4"]], "~ sub4 + group"))
B = M.dropna(subset=["age", "adv"]).copy(); B["age_z"] = (B.age - B.age.mean()) / B.age.std(); B["adv"] = B.adv.astype(int); models.append(write_c("cptac_B", B[["group", "age_z", "adv", "sub4"]], "~ age_z + adv + sub4 + group"))
pd.DataFrame(models, columns=["tag", "design"]).to_csv(O + "/models.csv", index=False)
