"""Step 10: figures (English) -> results/figures"""
import pandas as pd, numpy as np, matplotlib.pyplot as plt, seaborn as sns
from config import *
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
G = pd.read_csv(OUT / "multi_model_stability.csv", index_col=0)
# 1 stability heatmap
top = G.head(20); fig, ax = plt.subplots(figsize=(5.5, 6))
sns.heatmap(top[MODELS].set_axis(top.symbol), annot=True, fmt=".2f", cmap="viridis", vmin=0, vmax=1, ax=ax, cbar_kws={"label": "selection frequency"})
ax.set_title("Selection frequency over 50 training sets (6 models)"); plt.tight_layout(); plt.savefig(FIG / "stability_heatmap.png", dpi=200); plt.close()
# 2 threshold sensitivity
T = pd.read_csv(OUT / "threshold_sensitivity_counts.csv", index_col=0); T.columns = [int(float(c) * 100) for c in T.columns]
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
for n in ["5 models, >=3/5", "6 models, >=4/6", "6 models, >=3/6", "core: all 6"]: ax[0].plot(T.columns, T.loc[n], marker="o", label=n)
ax[0].set(xlabel="Stability threshold (%)", ylabel="Genes in consensus set", title="Consensus size vs threshold"); ax[0].legend(fontsize=7)
for m in MODELS: ax[1].plot(T.columns, T.loc[f"stable in {m}"], marker="o", label=m)
ax[1].set(xlabel="Stability threshold (%)", ylabel="Stable genes per model", title="Per-model stable genes"); ax[1].legend(fontsize=7)
plt.tight_layout(); plt.savefig(FIG / "threshold_sensitivity.png", dpi=200); plt.close()
# 3 model AUC
A = pd.read_csv(OUT / "model_auc_6models.csv", index_col=0); fig, ax = plt.subplots(figsize=(5, 3.5))
ax.bar(A.index, A.mean_AUC, yerr=A.sd_AUC, color="#4c72b0"); ax.set_ylim(0.8, 1.02); ax.set_ylabel("Out-of-fold AUC (50 splits)"); plt.xticks(rotation=30)
plt.tight_layout(); plt.savefig(FIG / "model_auc.png", dpi=200); plt.close()
# 4 leaky vs nested
try:
    N = pd.read_csv(OUT / "nested_cv_auc.csv"); fig, ax = plt.subplots(figsize=(3.8, 3.8))
    sns.stripplot(data=N, x="analysis", y="pooled_AUC", ax=ax, size=8); ax.set_ylim(0.5, 1.02); ax.set_title("Leaky vs nested CV")
    plt.tight_layout(); plt.savefig(FIG / "leaky_vs_nested.png", dpi=200); plt.close()
except FileNotFoundError: pass
# 5 external
try:
    E = pd.read_csv(OUT / "external_validation.csv"); fig, ax = plt.subplots(figsize=(7, 3.8)); w = 0.2
    for i, s in enumerate(E.strategy.unique()):
        d = E[E.strategy == s]; ax.bar(np.arange(len(d)) + i * w, d.AUC, w, yerr=[d.AUC - d.CI_low, d.CI_high - d.AUC], label=s, capsize=2)
    ax.set_xticks(np.arange(E.cohort.nunique()) + 1.5 * w); ax.set_xticklabels(E.cohort.unique()); ax.axhline(.5, ls="--", c="grey"); ax.set_ylabel("External AUC"); ax.legend(fontsize=7)
    plt.tight_layout(); plt.savefig(FIG / "external_validation.png", dpi=200); plt.close()
except FileNotFoundError: pass
# 6 lubrication association + marker score
for f, idx, col, val, name in [("lubrication_association.csv", "gene", "lub_gene", "rho_all", "lubrication_association"), ("marker_score_association.csv", "gene", "marker_set", "rho", "marker_score_association")]:
    try:
        D = pd.read_csv(OUT / f).pivot(index=idx, columns=col, values=val); fig, ax = plt.subplots(figsize=(0.7 * D.shape[1] + 2, 0.45 * D.shape[0] + 2))
        sns.heatmap(D, cmap="RdBu_r", center=0, vmin=-1, vmax=1, annot=True, fmt=".2f", ax=ax, cbar_kws={"label": "partial Spearman rho"}); plt.tight_layout(); plt.savefig(FIG / f"{name}.png", dpi=200); plt.close()
    except FileNotFoundError: pass
print("figures saved to", FIG)
