"""Step 9: association of stable biomarkers with cell-type MARKER SCORES (mean z of marker genes; not deconvolution)."""
import pandas as pd, numpy as np
from scipy import stats
from config import *
from utils import *
from assoc import partial_spearman, bh
L = pd.read_csv(OUT / "log_cpm.csv", index_col=0).T; lab = pd.read_csv(OUT / "labels.csv", index_col=0).iloc[:, 0]
lib = pd.read_csv(OUT / "libsize.csv", index_col=0).iloc[:, 0].loc[L.index]
S = by_symbol(L); stab = pd.read_csv(OUT / "stable_biomarkers.csv", index_col=0)
panel = [g for g in stab.symbol.unique() if g in S.columns]; oa = (lab.loc[S.index] == "OA").values
Z = (S - S.mean()) / S.std(); sc = {}
for k, v in MARKERS.items():
    v = [g for g in v if g in Z.columns and g not in panel]
    if len(v) >= 2: sc[k] = Z[v].mean(axis=1)
SC = pd.DataFrame(sc); SC.to_csv(OUT / "marker_scores.csv")
rows = [(g, k, *partial_spearman(S[g].values, SC[k].values, lib.values)) for g in panel for k in SC]
D = pd.DataFrame(rows, columns=["gene", "marker_set", "rho", "p"]); D["q"] = bh(D.p); D.to_csv(OUT / "marker_score_association.csv", index=False)
print(D.sort_values("p").head(15).round(3).to_string())
print("\nmarker score OA vs non-OA (Mann-Whitney p):", {k: round(stats.mannwhitneyu(SC[k][oa], SC[k][~oa]).pvalue, 4) for k in SC})
