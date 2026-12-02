"""Step 2: differential expression (pydeseq2), volcano plot."""
from config import *
import pandas as pd, numpy as np, matplotlib.pyplot as plt
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
cf = pd.read_csv(OUT / "counts_filtered.csv", index_col=0).T
meta = pd.read_csv(OUT / "labels.csv", index_col=0).loc[cf.index].rename(columns={"group": "condition"})
try:
    dds = DeseqDataSet(counts=cf, metadata=meta, design="~condition", quiet=True)
except Exception:
    dds = DeseqDataSet(counts=cf, metadata=meta, design_factors="condition", quiet=True)
dds.deseq2()
st = DeseqStats(dds, contrast=["condition", "OA", "nonOA"], quiet=True); st.summary()
res = st.results_df.dropna(subset=["padj"]); res.to_csv(OUT / "deseq2_results.csv")
deg = res[(res.padj < PADJ) & (res.log2FoldChange.abs() > LFC)]; deg.to_csv(OUT / "deg_genes.csv")
print(f"DEG (padj<{PADJ}, |log2FC|>{LFC}): {len(deg)} (up {int((deg.log2FoldChange>0).sum())}, down {int((deg.log2FoldChange<0).sum())})")
fig, ax = plt.subplots(figsize=(6, 5))
ax.scatter(res.log2FoldChange, -np.log10(res.padj), s=4, c="lightgrey")
ax.scatter(deg.log2FoldChange, -np.log10(deg.padj), s=6, c=np.where(deg.log2FoldChange > 0, "firebrick", "royalblue"))
ax.set_xlabel("log2 fold change (OA vs non-OA)"); ax.set_ylabel("-log10 adj. p"); plt.tight_layout()
plt.savefig(FIG / "volcano.png", dpi=200)
