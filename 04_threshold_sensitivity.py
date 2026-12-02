"""Step 4: stability-threshold sensitivity (40/50/60/70 %) and 5-model vs 6-model comparison."""
import pandas as pd, numpy as np
from config import *
from utils import is_artifact
F = pd.read_csv(OUT / "stability_freq_6models.csv", index_col=0)
G = F[~is_artifact(F.symbol)]; M5 = MODELS[:5]
rows, sets = [], {}
for t in THRESHOLDS:
    s5, s6 = (G[M5] >= t).sum(axis=1), (G[MODELS] >= t).sum(axis=1)
    for name, ser, k in [("5 models, >=3/5", s5, 3), ("6 models, >=4/6", s6, 4), ("6 models, >=3/6", s6, 3),
                         ("core: all 5", s5, 5), ("core: all 6", s6, 6)]:
        sets[(t, name)] = set(G.symbol[ser >= k]); rows.append((t, name, len(sets[(t, name)])))
    for m in MODELS: rows.append((t, f"stable in {m}", int((G[m] >= t).sum())))
T = pd.DataFrame(rows, columns=["threshold", "set", "n_genes"]).pivot(index="set", columns="threshold", values="n_genes")
T.to_csv(OUT / "threshold_sensitivity_counts.csv"); print(T.to_string())
R = pd.DataFrame({f"n_models@{int(t*100)}": (G[MODELS] >= t).sum(axis=1) for t in THRESHOLDS})
R.insert(0, "symbol", G.symbol); R["mean_freq"] = G[MODELS].mean(axis=1)
R = R.sort_values(["n_models@70", "n_models@50", "mean_freq"], ascending=False)
R.round(2).head(40).to_csv(OUT / "gene_robustness_top40.csv"); print(R.head(12).round(2).to_string())
a, b = sets[(0.5, "5 models, >=3/5")], sets[(0.5, "6 models, >=4/6")]
print(f"\n5-model consensus {sorted(a)}\n6-model consensus {sorted(b)}\ndropped when moving to 6 models: {sorted(a-b)}")
