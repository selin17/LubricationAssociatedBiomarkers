"""Step 5: association of stable biomarkers with lubrication-related genes (partial Spearman, library-size adjusted, BH-FDR).
Exploratory: association, not proof of lubrication impairment."""
import pandas as pd, numpy as np
from scipy import stats
from config import *
from utils import *
from assoc import partial_spearman, bh
L = pd.read_csv(OUT / "log_cpm.csv", index_col=0).T; lab = pd.read_csv(OUT / "labels.csv", index_col=0).iloc[:, 0]
lib = pd.read_csv(OUT / "libsize.csv", index_col=0).iloc[:, 0].loc[L.index]
S = by_symbol(L); stab = pd.read_csv(OUT / "stable_biomarkers.csv", index_col=0)
panel = [g for g in stab.symbol.unique() if g in S.columns]; lub = [g for g in LUB_ALL if g in S.columns]
print("panel:", panel, "\nlubrication genes present:", lub, "| missing:", [g for g in LUB_ALL if g not in S.columns])
grp = {g: k for k, v in LUB_GROUPS.items() for g in v}
oa = (lab.loc[S.index] == "OA").values
rows = []
for g in panel:
    for l in lub:
        if g == l: continue
        r1, p1 = partial_spearman(S[g].values, S[l].values, lib.values)
        r2, p2 = partial_spearman(S[g].values[oa], S[l].values[oa], lib.values[oa])
        rows.append((g, l, grp[l], r1, p1, r2, p2))
D = pd.DataFrame(rows, columns=["gene", "lub_gene", "group", "rho_all", "p_all", "rho_OA", "p_OA"])
D["q_all"] = bh(D.p_all); D["q_OA"] = bh(D.p_OA)
D["replicated"] = (D.q_all < 0.05) & (D.p_OA < 0.05) & (np.sign(D.rho_all) == np.sign(D.rho_OA))
D.to_csv(OUT / "lubrication_association.csv", index=False)
print(D[D.q_all < 0.05].sort_values("p_all").round(3).to_string() if (D.q_all < 0.05).any() else "no FDR-significant pair")
print("replicated in OA-only:", int(D.replicated.sum()), "of", len(D))
# exploratory Lubrication Imbalance Score (enzyme - production), z-scored genes; NOT validated
Z = (S[lub] - S[lub].mean()) / S[lub].std()
prod = [g for g in LUB_GROUPS["production"] if g in Z.columns]; enz = [g for g in LUB_GROUPS["enzyme"] if g in Z.columns]
lis = Z[enz].mean(axis=1) - Z[prod].mean(axis=1); lis.rename("LIS").to_csv(OUT / "lis_exploratory.csv")
u = stats.mannwhitneyu(lis[oa], lis[~oa]); print(f"LIS (exploratory) OA vs non-OA Mann-Whitney p={u.pvalue:.3g}")
