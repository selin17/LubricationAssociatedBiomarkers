import numpy as np, pandas as pd
from config import *

def load_discovery():
    """returns X (samples x genes, log2CPM, top-variance genes), y (1=OA), sym (gene->symbol), lib (log10 library size)"""
    lc = pd.read_csv(OUT / "log_cpm.csv", index_col=0)
    lab = pd.read_csv(OUT / "labels.csv", index_col=0).iloc[:, 0]
    lib = pd.read_csv(OUT / "libsize.csv", index_col=0).iloc[:, 0]
    y = (lab == "OA").astype(int).loc[lc.columns]
    return lc.T, y, lib.loc[lc.columns]

def top_variable(X):
    return X[X.var().nlargest(N_VARIABLE).index]

def symbol_of(cols):
    return pd.Series(pd.Index(cols).str.split("_", n=1).str[1], index=cols)

def is_artifact(sym):
    """ribosomal genes and hyphenated read-through/fusion genes are excluded from consensus sets"""
    return sym.str.match(r"^(RPL|RPS|MRPL|MRPS)\d") | sym.str.contains("-")

def by_symbol(X):
    """collapse duplicate symbols (keep highest mean) -> columns are symbols"""
    s = symbol_of(X.columns)
    m = X.mean()
    keep = m.groupby(s.values).idxmax()
    out = X[keep.values]; out.columns = keep.index
    return out

def log_cpm(counts):
    return np.log2(counts / counts.sum() * 1e6 + 1)
