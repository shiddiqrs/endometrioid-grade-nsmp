import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import logrank_test
D = sys.argv[1]
M = pd.read_csv(D + "/cptac_meta.csv", index_col=0); f = pd.read_csv(D + "/cptac_followup_raw.csv", index_col=0).loc[M.index]
C = pd.read_csv(D + "/cptac_counts.csv", index_col=0); names = pd.read_csv(D + "/cptac_gene_names.csv", index_col=0)
lib = C.sum(); cpm = np.log2(C.div(lib, axis=1) * 1e6 + 1); sym = names.gene_name
for g in ["DHRS2", "RBP4"]: M[g] = cpm.loc[sym.index[sym == g][0]].reindex(M.index)
for g in ["DHRS2", "RBP4"]: M[g + "_z"] = (M[g] - M[g].mean()) / M[g].std()
M["age_z"] = (M.age - M.age.mean()) / M.age.std(); M["adv"] = (M.stage_grp == "II-IV").astype(float).where(M.stage_grp.notna()); M["g3"] = (M.group == "high").astype(float)
for s in ["hyper", "CNH", "amb"]: M["sub_" + s] = (M.sub4 == s).astype(float)   # ref NSMP
# OS
dead = f.vital.eq("Dead"); last = f.d_lfu_dx.fillna(f.d_lfu_fu)
M["OS_t"] = np.where(dead, f.d_death, last) / 30.4375; M["OS_e"] = dead.astype(float)
M.loc[f.vital.eq("Not Reported") & last.isna(), ["OS_t", "OS_e"]] = np.nan
# PFS: recurrence/progression or death
rec_day = f.d_rec_dx.fillna(f.d_rec_fu); por = f.por_dx.eq("yes") | f.por_fu.fillna("").str.contains("Yes")
pfs_t = pd.Series(np.nan, index=M.index); pfs_e = pd.Series(np.nan, index=M.index)
for c in M.index:
    cands = [x for x in [rec_day[c] if por[c] else np.nan, f.d_death[c] if dead[c] else np.nan] if pd.notna(x)]
    if cands: pfs_t[c] = min(cands); pfs_e[c] = 1.0
    elif por[c]: pass                       # recurrence reported but undated -> excluded from PFS
    elif pd.notna(last[c]): pfs_t[c] = last[c]; pfs_e[c] = 0.0
M["PFS_t"] = pfs_t / 30.4375; M["PFS_e"] = pfs_e
M.loc[(M.OS_t <= 0), ["OS_t", "OS_e"]] = np.nan; M.loc[(M.PFS_t <= 0), ["PFS_t", "PFS_e"]] = np.nan
print("OS: n=%d events=%d | median FU %.1f mo | PFS: n=%d events=%d (recurrence reported but undated, excluded: %d)" % (M.OS_t.notna().sum(), M.OS_e.sum(), M.OS_t.median(), M.PFS_t.notna().sum(), M.PFS_e.sum(), int((por & M.PFS_t.isna()).sum())))
print("events by estimated subtype (OS):", M.groupby("sub4").OS_e.sum().to_dict(), "| n:", M.sub4.value_counts().to_dict())
def cox(d, t, e, cols, label):
    x = d[[t, e] + cols].dropna()
    if x[e].sum() < 5: print(f"  [{label}] too few events"); return
    s = CoxPHFitter(penalizer=0.0).fit(x, t, e).summary; r = s.loc[cols[0]]
    extra = "; ".join(f"{c}: HR {s.loc[c,'exp(coef)']:.2f} (p={s.loc[c,'p']:.2g})" for c in cols[1:] if c in ("g3", "adv", "sub_CNH"))
    print(f"  [{label}] n={len(x)} ev={int(x[e].sum())}: HR {r['exp(coef)']:.2f} ({r['exp(coef) lower 95%']:.2f}-{r['exp(coef) upper 95%']:.2f}) p={r['p']:.3g}" + (f" | {extra}" if extra else ""))
subs = {"all endometrioid": M, "non-CN-high": M[M.sub4 != "CNH"]}
for gene in ["DHRS2", "RBP4"]:
    z = gene + "_z"; print(f"\n##### {gene} (HR per 1 SD of log2 CPM)")
    for nm, d in subs.items():
        for ep in ["OS", "PFS"]:
            print(f" {nm} | {ep}")
            cox(d, ep + "_t", ep + "_e", [z], "univariable"); cox(d, ep + "_t", ep + "_e", [z, "age_z", "adv"], "+age+stage")
            cox(d, ep + "_t", ep + "_e", [z, "age_z", "adv", "g3"], "+age+stage+grade3")
            sc = [z, "age_z", "adv", "g3", "sub_hyper", "sub_amb"] if nm == "non-CN-high" else [z, "age_z", "adv", "g3", "sub_hyper", "sub_CNH", "sub_amb"]
            cox(d, ep + "_t", ep + "_e", sc, "+age+stage+grade3+subtype")
# KM median split OS and PFS, DHRS2, all endometrioid
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
for a, ep in zip(ax, ["OS", "PFS"]):
    d = M.dropna(subset=[ep + "_t"]); hi = d.DHRS2 >= d.DHRS2.median(); k = KaplanMeierFitter()
    for msk, lab, c in [(hi, "High", "#c0392b"), (~hi, "Low", "#2c7fb8")]: k.fit(d[ep + "_t"][msk], d[ep + "_e"][msk], label=f"DHRS2 {lab} (n={msk.sum()})"); k.plot_survival_function(ax=a, ci_show=False, color=c)
    p = logrank_test(d[ep + "_t"][hi], d[ep + "_t"][~hi], d[ep + "_e"][hi], d[ep + "_e"][~hi]).p_value; a.set_title(f"CPTAC-3 {ep}: DHRS2 median split, log-rank p={p:.2f}"); a.set_xlabel("Months"); print(f"KM {ep} log-rank p={p:.3f}")
plt.tight_layout(); plt.savefig(D + "/figures/km_cptac_DHRS2.png", dpi=200); plt.close(); M.to_csv(D + "/cptac_survival_table.csv")
print("\nDHRS2 expression by grade (median log2CPM): G1/2 %.2f vs G3 %.2f" % (M[M.group == 'low'].DHRS2.median(), M[M.group == 'high'].DHRS2.median()))
