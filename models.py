"""The 6 models and how each one 'selects' genes. Used by step 03 and nested CV (step 08)."""
import numpy as np
from scipy.stats import binom
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier, GradientBoostingClassifier
from sklearn.svm import LinearSVC
from sklearn.feature_selection import RFE
from config import *

def boruta_select(Xtr, ytr, seed, n_iter=BORUTA_ITER, alpha=BORUTA_ALPHA, perc=BORUTA_PERC, depth=5):
    """Boruta (own light implementation): a gene scores a 'hit' when its RF importance beats the perc-th
    percentile of permuted shadow features; BH-corrected binomial test over n_iter iterations.
    NOTE: Boruta is RF-based, so it is NOT an independent model family."""
    rng = np.random.RandomState(seed); p = Xtr.shape[1]; hits = np.zeros(p)
    rf = RandomForestClassifier(n_estimators=100, max_depth=depth, class_weight="balanced", n_jobs=2)
    for _ in range(n_iter):
        sh = np.apply_along_axis(rng.permutation, 0, Xtr)
        rf.set_params(random_state=rng.randint(1e6)).fit(np.hstack([Xtr, sh]), ytr)
        imp = rf.feature_importances_
        hits += imp[:p] > np.percentile(imp[p:], perc)
    pv = binom.sf(hits - 1, n_iter, 0.5)
    o = np.argsort(pv); ok = pv[o] <= alpha * np.arange(1, p + 1) / p
    k = ok.nonzero()[0].max() + 1 if ok.any() else 0
    return o[:k], hits

def select(model, Xtr, ytr, seed=SEED, boruta_iter=BORUTA_ITER):
    """returns indices of genes selected by `model` on the training data (already scaled)."""
    if model == "LASSO":
        e = LogisticRegression(penalty="l1", solver="liblinear", C=0.5, class_weight="balanced").fit(Xtr, ytr)
        return np.where(e.coef_[0] != 0)[0]
    if model == "ElasticNet":
        e = LogisticRegression(penalty="elasticnet", solver="saga", l1_ratio=0.5, C=0.5, class_weight="balanced", max_iter=5000).fit(Xtr, ytr)
        return np.argsort(-np.abs(e.coef_[0]))[:TOP_K]
    if model == "SVM-RFE":
        e = RFE(LinearSVC(C=0.01, class_weight="balanced", max_iter=5000), n_features_to_select=TOP_K, step=0.3).fit(Xtr, ytr)
        return np.where(e.support_)[0]
    if model == "RF":
        e = RandomForestClassifier(n_estimators=300, class_weight="balanced", random_state=SEED, n_jobs=2).fit(Xtr, ytr)
        return np.argsort(-e.feature_importances_)[:TOP_K]
    if model == "GradBoost":
        e = GradientBoostingClassifier(n_estimators=100, max_depth=2, subsample=0.8, max_features="sqrt", random_state=SEED).fit(Xtr, ytr)
        return np.argsort(-e.feature_importances_)[:TOP_K]
    if model == "Boruta":
        idx, hits = boruta_select(Xtr, ytr, seed, n_iter=boruta_iter)
        return idx if len(idx) else np.argsort(-hits)[:3]       # fallback: top-3 by hits
    raise ValueError(model)
