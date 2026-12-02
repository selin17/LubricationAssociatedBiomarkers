"""Step 1: filter low-count genes, log2(CPM+1), labels, library size."""
from config import *
import numpy as np, pandas as pd
from utils import log_cpm
c = pd.read_csv(DATA, sep="\t", index_col=0).round().astype(int)
lib = c.sum()
keep = (c >= MIN_COUNT).sum(axis=1) >= MIN_SAMPLES
cf = c[keep]
lab = pd.Series(np.where(c.columns.str.startswith("non-OA"), "nonOA", "OA"), index=c.columns, name="group")
cf.to_csv(OUT / "counts_filtered.csv"); log_cpm(cf).to_csv(OUT / "log_cpm.csv")
lab.to_csv(OUT / "labels.csv"); np.log10(lib).rename("log10_lib").to_csv(OUT / "libsize.csv")
print(f"genes: {c.shape[0]} -> {cf.shape[0]} | samples: {lab.value_counts().to_dict()}")
