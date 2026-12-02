"""Step 3: 6-model stability selection over 50 shared training sets.
f(g,m) = (# training sets in which model m selects gene g) / 50.  Stable for model m if f >= FREQ_THR."""
import pickle, sys
import numpy as np, pandas as pd
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.metrics import roc_auc_score
from sklearn.ensemble import RandomForestClassifier
from config import *
from utils import *
from models import select

freq_f, auc_f, ck = OUT / "stability_freq_6models.csv", OUT / "model_auc_6models.csv", OUT / "_ckpt.pkl"
X, y, lib = load_discovery(); X = top_variable(X); sym = symbol_of(X.columns)
if not (freq_f.exists() and auc_f.exists()) or "--force" in sys.argv:
    cv = RepeatedStratifiedKFold(n_splits=CV_SPLITS, n_repeats=CV_REPEATS, random_state=SEED)
    cnt = {m: pd.Series(0.0, index=X.columns) for m in MODELS}
    auc = {m: [] for m in MODELS}; nsel = {m: [] for m in MODELS}; n = 0
    if ck.exists(): cnt, auc, nsel, n = pickle.load(open(ck, "rb")); print("resumed at", n)
    for i, (tr, te) in enumerate(cv.split(X, y)):
        if i < n: continue
        sc = StandardScaler().fit(X.iloc[tr]); Xtr, Xte = sc.transform(X.iloc[tr]), sc.transform(X.iloc[te])
        ytr, yte = y.iloc[tr].values, y.iloc[te].values
        for m in MODELS:
            idx = select(m, Xtr, ytr, seed=SEED + i)
            # performance of a classifier trained ONLY on the genes selected in this training set
            clf = RandomForestClassifier(n_estimators=200, class_weight="balanced", random_state=SEED, n_jobs=2).fit(Xtr[:, idx], ytr) if m == "Boruta" else None
            if m == "Boruta": score = clf.predict_proba(Xte[:, idx])[:, 1]
            else:
                from sklearn.linear_model import LogisticRegression
                lr = LogisticRegression(C=0.1, class_weight="balanced", max_iter=2000).fit(Xtr[:, idx], ytr)
                score = lr.predict_proba(Xte[:, idx])[:, 1]
            cnt[m].iloc[idx] += 1; nsel[m].append(len(idx))
            if len(set(yte)) == 2: auc[m].append(roc_auc_score(yte, score))
        n += 1
        if n % 5 == 0: print("training set", n, "/", CV_SPLITS * CV_REPEATS, flush=True); pickle.dump((cnt, auc, nsel, n), open(ck, "wb"))
    F = pd.DataFrame({m: cnt[m] / n for m in MODELS}); F.insert(0, "symbol", sym); F.to_csv(freq_f)
    pd.DataFrame({"mean_AUC": {m: np.mean(a) for m, a in auc.items()}, "sd_AUC": {m: np.std(a) for m, a in auc.items()},
                  "mean_n_selected": {m: np.mean(v) for m, v in nsel.items()}}).round(3).to_csv(auc_f)
    if ck.exists(): ck.unlink()
else:
    print("using cached", freq_f.name, "(run with --force to recompute)")

F = pd.read_csv(freq_f, index_col=0)
G = F[~is_artifact(F.symbol)].copy()
G["n_models"] = (G[MODELS] >= FREQ_THR).sum(axis=1); G["mean_freq"] = G[MODELS].mean(axis=1)
G["AUC_raw"] = [roc_auc_score(y, X[g]) for g in G.index]
G["direction"] = np.where(G.AUC_raw >= 0.5, "higher in OA", "lower in OA")
G["AUC_oriented"] = np.maximum(G.AUC_raw, 1 - G.AUC_raw)
deg = pd.read_csv(OUT / "deg_genes.csv", index_col=0)
G["is_DEG"] = G.index.isin(deg.index); G["log2FC"] = deg["log2FoldChange"].reindex(G.index)
G = G.sort_values(["n_models", "mean_freq"], ascending=False); G.to_csv(OUT / "multi_model_stability.csv")
stab = G[G.n_models >= MIN_MODELS].copy()
stab["tier"] = np.where(stab.n_models == len(MODELS), "core", "supporting"); stab.to_csv(OUT / "stable_biomarkers.csv")
print(pd.read_csv(auc_f, index_col=0).to_string())
print(f"\nconsensus (>= {MIN_MODELS}/{len(MODELS)} models at f>={FREQ_THR}): {len(stab)} genes")
print(stab[["symbol", "n_models", "mean_freq", "direction", "AUC_oriented", "is_DEG", "log2FC", "tier"]].round(2).to_string())
