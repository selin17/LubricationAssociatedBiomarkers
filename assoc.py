import numpy as np, pandas as pd
from scipy import stats
def partial_spearman(a, b, cov):
    """Spearman correlation of a and b after rank-residualising both on covariate (log library size)."""
    ra, rb, rc = (stats.rankdata(v) for v in (a, b, cov))
    def res(r):
        A = np.c_[np.ones_like(rc), rc]; beta = np.linalg.lstsq(A, r, rcond=None)[0]; return r - A @ beta
    ea, eb = res(ra), res(rb); r = np.corrcoef(ea, eb)[0, 1]
    n = len(a); t = r * np.sqrt((n - 3) / max(1e-12, 1 - r * r)); p = 2 * stats.t.sf(abs(t), n - 3)
    return r, p
def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p); q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]; return np.minimum(q, 1)
