import sys, json, numpy as np, pandas as pd, warnings
warnings.filterwarnings("ignore")
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import statsmodels.api as sm
D = sys.argv[1]; FF = D + "/figures_final"; TT = D + "/tables_final"
# ---------- Figure 1: study design
fig, ax = plt.subplots(figsize=(14, 7.2)); ax.axis("off"); ax.set_xlim(0, 14); ax.set_ylim(0, 7.2)
def box(x, y, w, h, txt, fc, fs=8.6, bold=False):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.04,rounding_size=0.12", fc=fc, ec="#555555", lw=1)); ax.text(x + w / 2, y + h / 2, txt, ha="center", va="center", fontsize=fs, fontweight="bold" if bold else "normal", wrap=True)
def arrow(x1, y1, x2, y2): ax.annotate("", xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle="->", color="#555555", lw=1.2))
box(0.2, 5.3, 4.1, 1.7, "DISCOVERY\nTCGA-UCEC CN-low endometrioid\n(NSMP-equivalent)\nRNA-seq, n = 136: 24 G3 vs 112 G1/G2\nDESeq2, age- and stage-adjusted", "#f6d5d1", 8.6, True)
box(5.0, 5.3, 4.2, 1.7, "CHECKS ON THE DISCOVERY RESULT\noutlier samples · stromal content · tissue site (batch)\nmutation and copy-number background\nTP53/POLE-mutated tumours excluded\nPyDESeq2 vs R DESeq2", "#fbeec1", 8.6)
box(9.9, 5.3, 3.9, 1.7, "RESULT\n690 DEGs (312 up, 378 down)\nproliferation up, ER/PR signalling down\nDHRS2 most prominent gene", "#dceccd", 9, True)
arrow(4.3, 6.15, 5.0, 6.15); arrow(9.2, 6.15, 9.9, 6.15)
box(0.2, 2.9, 3.2, 1.7, "VALIDATION (transcriptome)\nGSE17025 stage I (n = 79)\nexpO (n = 82)\nGSE24537 (n = 22; G3 vs G1)\nCPTAC-3 RNA-seq (n = 178)", "#d6e6f5", 8.6)
box(3.7, 2.9, 3.1, 1.7, "PROTEIN LEVEL\nCPTAC-3 proteome and\nphosphoproteome\n(94 tumours with RNA-seq)", "#d6e6f5", 8.6)
box(7.1, 2.9, 3.3, 1.7, "GENERALITY\nTCGA subtype strata\n(CN-low, MSI, POLE; n = 381)\nCPTAC-3 non-CN-high\nmeta-analysis of 4 cohorts", "#d6e6f5", 8.6)
box(10.7, 2.9, 3.1, 1.7, "CLINICAL CONTEXT\nSurvival (TCGA, CPTAC-3)\nKi-67 (MKI67) and IHC-feasible\nmarker panels", "#d6e6f5", 8.6)
arrow(11.8, 5.3, 1.8, 4.6); arrow(11.8, 5.3, 5.2, 4.6); arrow(11.8, 5.3, 8.7, 4.6); arrow(11.8, 5.3, 12.2, 4.6)
box(0.2, 0.5, 13.6, 1.6, "NOT REPLICATED / NOT SUPPORTED (reported as such)\nEMT, angiogenesis, coagulation (reversed or absent in other cohorts)   |   mTORC1 activity (no increase in phospho-RPS6)   |   RBP4 (unstable)\nprognostic value of DHRS2 or of the signature beyond grade and stage   |   NSMP-specific validation (only 4 NSMP-like G3 tumours in CPTAC-3)", "#eeeeee", 8.6)
arrow(7.0, 2.9, 7.0, 2.1); plt.tight_layout(); plt.savefig(FF + "/Figure1_design.png", dpi=300); plt.savefig(FF + "/Figure1_design.pdf"); plt.close(); print("Figure 1 saved")
# ---------- Figure 5: protein / phosphoprotein effects
S = pd.read_csv(D + "/pdc/protein_scores_by_case.csv", index_col=0)
for df in (S,): df["sub_hyper"] = (df.sub4 == "hyper").astype(float); df["sub_amb"] = (df.sub4 == "amb").astype(float); df["sub_CNH"] = (df.sub4 == "CNH").astype(float)
def fit(y, d, cov):
    x = d[[y, "g3"] + cov].join([]).dropna(); ys = (x[y] - x[y].mean()) / x[y].std(); r = sm.OLS(ys, sm.add_constant(x[["g3"] + cov].astype(float))).fit(); return r.params["g3"], r.bse["g3"], len(x), int(x.g3.sum()), r.pvalues["g3"]
prots = [("TOP2A", "TOP2A"), ("MKI67", "Ki-67 (MKI67)"), ("CCNB1", "Cyclin B1"), ("prolif_protein", "E2F + G2-M protein score"), ("ESR1", "ER (ESR1)"), ("PGR", "PR (PGR)"), ("ER_early_protein", "Estrogen-response protein score"), ("MUC1", "MUC1"), ("L1CAM", "L1CAM (n = 89)"), ("STAT1", "STAT1"), ("DHRS2", "DHRS2 (detected in 32 tumours)"), ("RBP4", "RBP4")]
rows = []
for g, lab in prots:
    if g in S.columns: b, se, n, ng, p = fit(g, S, ["adv", "sub_hyper", "sub_amb", "sub_CNH"]); rows.append((lab, b, se, n, ng, p))
P = pd.DataFrame(rows, columns=["protein", "effect", "se", "n", "n_G3", "p"]); P.to_csv(TT + "/protein_effects_allendometrioid.csv", index=False)
ph = pd.read_csv(D + "/pdc/phospho_grade_effects.csv"); ph = ph[ph.cohort == "all"]
want = [("TOP2A", "s1247"), ("RPS6", "s235s236"), ("EIF4EBP1", "s65"), ("FOXO3", "s253"), ("PGR", "s162")]
fig, ax = plt.subplots(1, 2, figsize=(13, 5.4), gridspec_kw={"width_ratios": [1.1, 1]}); a = ax[0]
for i, r in P.iterrows(): a.errorbar(r.effect, i, xerr=1.96 * r.se, fmt="o", color="#c0392b" if r.effect > 0 else "#2c7fb8", capsize=2, ms=5); a.text(3.0, i, f"P = {r.p:.2g}", fontsize=7.5, va="center", ha="left")
a.axvline(0, c="k", lw=.6); a.set_yticks(range(len(P))); a.set_yticklabels(P.protein, fontsize=8.5); a.invert_yaxis(); a.set_xlim(-2.2, 4.2); a.set_xlabel("G3 vs G1/G2, protein abundance (SD units)"); a.set_title("A  Protein abundance (CPTAC-3 proteome; all endometrioid,\nn = 94, 25 G3; adjusted for stage and estimated subtype)", fontsize=9.5, loc="left")
b = ax[1]; yy = 0; lab_y = []
for g, s_ in want:
    for kind, col, off in [("raw", "#444444", -0.12), ("protein-normalised", "#c0392b", 0.12)]:
        r = ph[(ph.gene == g) & (ph.site == s_) & (ph.kind == kind)]
        if len(r): r = r.iloc[0]; b.errorbar(r.effect, yy + off, xerr=[[r.effect - r.lo], [r.hi - r.effect]], fmt="o", color=col, capsize=2, ms=4.5, label=kind if yy == 0 else None)
    lab_y.append(f"{g} {s_.upper()}"); yy += 1
b.axvline(0, c="k", lw=.6); b.set_yticks(range(len(want))); b.set_yticklabels(lab_y, fontsize=8.5); b.invert_yaxis(); b.set_xlabel("G3 vs G1/G2, phosphosite abundance (SD units)"); b.legend(frameon=False, fontsize=8, loc="lower right"); b.set_title("B  Selected phosphosites (all endometrioid)\nraw and protein-normalised", fontsize=9.5, loc="left")
plt.tight_layout(); plt.savefig(FF + "/Figure5_protein.png", dpi=300); plt.savefig(FF + "/Figure5_protein.pdf"); plt.close(); print("Figure 5 saved; phospho rows found:", {f"{g}_{s_}": int(((ph.gene == g) & (ph.site == s_)).sum()) for g, s_ in want})
