"""Step 8: leakage check. LEAKY = panel chosen on ALL samples, then cross-validated.
NESTED = the full 6-model stability selection is re-run inside every outer training fold only."""
import numpy as np, pandas as pd, sys
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import RepeatedStratifiedKFold, StratifiedKFold
from sklearn.metrics import roc_auc_score
from config import *
from utils import *
from models import select

X, y, _ = load_discovery(); X = top_variable(X); cols = np.array(X.columns); sym = symbol_of(X.columns)
art = is_artifact(sym).values
stab = pd.read_csv(OUT / "stable_biomarkers.csv", index_col=0)
def fitpred(Xtr, ytr, Xte):
    sc = StandardScaler().fit(Xtr); lr = LogisticRegression(C=0.1, class_weight="balanced", max_iter=2000).fit(sc.transform(Xtr), ytr)
    return lr.predict_proba(sc.transform(Xte))[:, 1]
# ---- leaky: panel fixed on all samples ----
panel = [g for g in stab.index if g in X.columns]
leaky = []
cv = RepeatedStratifiedKFold(n_splits=NESTED_OUTER[0], n_repeats=NESTED_OUTER[1], random_state=SEED)
sp = list(cv.split(X, y))
for r in range(NESTED_OUTER[1]):
    oof = np.zeros(len(y))
    for tr, te in sp[r * NESTED_OUTER[0]:(r + 1) * NESTED_OUTER[0]]:
        oof[te] = fitpred(X.iloc[tr][panel], y.iloc[tr], X.iloc[te][panel])
    leaky.append(roc_auc_score(y, oof))
print("LEAKY pooled AUC per repeat:", np.round(leaky, 3), "| panel:", list(sym[panel]))

# ---- nested ----
nested, psize, pgenes = [], [], []
for r in range(NESTED_OUTER[1]):
    oof = np.zeros(len(y))
    for k, (tr, te) in enumerate(sp[r * NESTED_OUTER[0]:(r + 1) * NESTED_OUTER[0]]):
        Xtr, ytr = X.iloc[tr], y.iloc[tr].values
        inner = StratifiedKFold(NESTED_INNER_SPLITS, shuffle=True, random_state=SEED + r * 10 + k)
        cnt = {m: np.zeros(X.shape[1]) for m in MODELS}; n = 0
        for itr, _ in inner.split(Xtr, ytr):
            sc = StandardScaler().fit(Xtr.iloc[itr]); Z = sc.transform(Xtr.iloc[itr])
            for m in MODELS:
                cnt[m][select(m, Z, ytr[itr], seed=SEED + n, boruta_iter=NESTED_BORUTA_ITER)] += 1
            n += 1
        f = pd.DataFrame({m: cnt[m] / n for m in MODELS}, index=cols)
        nm = (f >= FREQ_THR).sum(axis=1).values.copy(); nm[art] = 0
        sel = np.where(nm >= MIN_MODELS)[0]
        if len(sel) < 2: sel = np.argsort(-(f.mean(axis=1).values * (~art)))[:3]      # fallback: top-3 by mean frequency
        psize.append(len(sel)); pgenes.append(list(sym.iloc[sel]))
        oof[te] = fitpred(Xtr.iloc[:, sel], ytr, X.iloc[te].iloc[:, sel])
        print(f"repeat {r+1} fold {k+1}: panel size {len(sel)}  {list(sym.iloc[sel])[:6]}", flush=True)
    nested.append(roc_auc_score(y, oof))
print("NESTED pooled AUC per repeat:", np.round(nested, 3))
pd.DataFrame({"analysis": ["leaky"] * len(leaky) + ["nested"] * len(nested), "repeat": list(range(len(leaky))) + list(range(len(nested))),
              "pooled_AUC": leaky + nested}).to_csv(OUT / "nested_cv_auc.csv", index=False)
freq = pd.Series([g for p in pgenes for g in p]).value_counts()
(freq / len(pgenes)).rename("fraction_of_outer_folds").to_csv(OUT / "nested_panel_gene_frequency.csv")
print("panel size per fold:", psize); print("genes selected in outer folds (fraction):\n", (freq / len(pgenes)).head(10).round(2).to_string())
