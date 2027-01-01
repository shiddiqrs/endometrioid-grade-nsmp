import numpy as np, pandas as pd, gseapy as gp
def collapse(X, sym):
    X = X.copy(); X["sym"] = sym.reindex(X.index).values; X = X.dropna(subset=["sym"]); X["_m"] = X.drop(columns="sym").mean(axis=1)
    return X.sort_values("_m", ascending=False).drop_duplicates("sym").set_index("sym").drop(columns="_m")
def zs(X): X = X[X.var(axis=1) > 0]; return X.sub(X.mean(axis=1), axis=0).div(X.std(axis=1), axis=0)
def load(D, sigfile="deg_final_stage.csv"):
    H = gp.get_library("MSigDB_Hallmark_2020", organism="Human")
    disc = pd.read_csv(D + "/" + sigfile, index_col=0).dropna(subset=["padj"]); disc = disc[disc.gene_name.notna()].drop_duplicates("gene_name").set_index("gene_name")
    sig = disc[(disc.padj < .05) & (disc.lfc_shrunk.abs() > .58)]; UP = list(sig.index[sig.lfc_shrunk > 0]); DN = list(sig.index[sig.lfc_shrunk < 0])
    SETS = {"prolif": H["E2F Targets"] + H["G2-M Checkpoint"], "ER_early": H["Estrogen Response Early"]}
    out = {}
    def scores(Z):
        S = pd.DataFrame({k: Z.loc[[g for g in set(v) if g in Z.index]].mean() for k, v in SETS.items()})
        S["sig720"] = Z.loc[[g for g in UP if g in Z.index]].mean() - Z.loc[[g for g in DN if g in Z.index]].mean()
        for g in ["MKI67", "TOP2A", "CCNB1", "BIRC5", "CCNE1", "ESR1", "PGR", "AR", "DHRS2", "MUC1"]:
            if g in Z.index: S[g] = Z.loc[g]
        return S
    names = pd.read_csv(D + "/gene_names.csv", index_col=0).gene_name
    L = zs(collapse(pd.read_csv(D + "/log2_norm_final_stage.csv", index_col=0), names)); meta = pd.read_csv(D + "/meta_used.csv", index_col=0).loc[L.columns]; clin = pd.read_csv(D + "/clinical.csv", index_col=0)
    S = scores(L); S["g3"] = (meta.group == "high").astype(float); S["grade"] = clin.loc[S.index, "GRADE"].str.extract(r"G(\d)", expand=False).astype(float)
    S["adv"] = (pd.read_csv(D + "/stage_gdc.csv", index_col=0)["stage3"].reindex(S.index) == "II-IV").astype(float).where(pd.read_csv(D + "/stage_gdc.csv", index_col=0)["stage3"].reindex(S.index).notna()); out["TCGA CN-low"] = (S, [], L)
    C = pd.read_csv(D + "/cptac_counts.csv", index_col=0); cn = pd.read_csv(D + "/cptac_gene_names.csv", index_col=0).gene_name; M = pd.read_csv(D + "/cptac_meta.csv", index_col=0); A = M[M.sub4.isin(["NSMP", "hyper", "amb"])]
    Lc = zs(collapse(np.log2(C.div(C.sum(), axis=1) * 1e6 + 1)[A.index], cn)); P = scores(Lc); P["g3"] = (A.group == "high").astype(float); P["grade"] = A.grade.str.extract(r"G(\d)", expand=False).astype(float)
    P["adv"] = (A.stage_grp == "II-IV").astype(float).where(A.stage_grp.notna()); P["sub_hyper"] = (A.sub4 == "hyper").astype(float); P["sub_amb"] = (A.sub4 == "amb").astype(float); out["CPTAC-3 non-CN-high"] = (P, ["sub_hyper", "sub_amb"], Lc)
    V = pd.read_csv(D + "/validation_expr.csv", index_col=0); vm = pd.read_csv(D + "/validation_meta.csv", index_col=0); Lv = zs(V[vm.index]); G = scores(Lv); G["g3"] = (vm.group == "high").astype(float); G["grade"] = vm.grade.astype(float); out["GSE17025 stage I"] = (G, [], Lv)
    return out
