"""Step 6: biological pathways (Enrichr via gseapy; needs INTERNET for the enrichment part).
With only 2-3 stable genes, enrichment on the panel itself is meaningless, so:
  (a) genes co-expressed with the CORE stable genes in OA samples only (|rho|>=0.6, BH-FDR<0.05) are found (works offline)
  (b) GO Biological Process 2023 / Reactome 2022 / KEGG 2021 enrichment on that list (a) and on up-regulated DEGs (c)
  (d) terms matching lubrication keywords (config.LUB_KEYWORDS) are flagged.
Outputs: coexpressed_genes.csv, pathway_coexpression.csv, pathway_deg_up.csv, figures/pathway_plot.png
If Enrichr is unreachable the gene lists are saved so they can be pasted into https://maayanlab.cloud/Enrichr/"""
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from scipy.stats import t as tdist
from config import *
from utils import symbol_of
from assoc import bh

X = pd.read_csv(OUT / "log_cpm.csv", index_col=0)
lab = pd.read_csv(OUT / "labels.csv", index_col=0).iloc[:, 0].loc[X.columns]
sym = symbol_of(X.index)
stab = pd.read_csv(OUT / "stable_biomarkers.csv", index_col=0)
core = stab[stab.tier == "core"]
if core.empty: core = stab
print("core genes:", list(core.symbol))
oa = X.loc[:, lab == "OA"]; n = oa.shape[1]
R = oa.rank(axis=1).values; R = R - R.mean(axis=1, keepdims=True); Rn = R / np.sqrt((R ** 2).sum(axis=1, keepdims=True))
co = {}
for gid in core.index:
    rho = Rn @ Rn[oa.index.get_loc(gid)]
    p = 2 * tdist.sf(np.abs(rho * np.sqrt((n - 2) / (1 - rho ** 2 + 1e-12))), n - 2)
    hit = (np.abs(rho) >= 0.6) & (bh(p) < 0.05)
    for i in np.where(hit)[0]:
        s = sym.iloc[i]
        if s not in set(core.symbol): co[s] = max(co.get(s, 0), abs(rho[i]))
co = pd.Series(co).sort_values(ascending=False); co.rename("max_abs_rho").to_csv(OUT / "coexpressed_genes.csv")
print(f"co-expressed genes (OA only): {len(co)}")
deg = pd.read_csv(OUT / "deg_genes.csv", index_col=0); up = sorted(set(symbol_of(deg.index[deg.log2FoldChange > 0])))
open(OUT / "coexpressed_symbols.txt", "w").write("\n".join(co.index)); open(OUT / "deg_up_symbols.txt", "w").write("\n".join(up))

def enrich(genes, name):
    import gseapy as gp
    r = gp.enrichr(gene_list=list(genes), gene_sets=["GO_Biological_Process_2023", "Reactome_2022", "KEGG_2021_Human"], organism="human", outdir=None).results
    r = r[r["Adjusted P-value"] < 0.05].sort_values("Adjusted P-value").copy()
    r["lubrication_related"] = r.Term.str.lower().apply(lambda t: any(k in t for k in LUB_KEYWORDS))
    r.to_csv(OUT / f"pathway_{name}.csv", index=False)
    print(f"\n[{name}] significant terms: {len(r)} | lubrication-related: {int(r.lubrication_related.sum())}")
    print(r[["Gene_set", "Term", "Adjusted P-value", "Overlap", "lubrication_related"]].head(12).to_string(index=False)); return r
try:
    r1 = enrich(co.index, "coexpression") if len(co) >= 10 else None
    r2 = enrich(up, "deg_up")
    top = (r1 if r1 is not None and len(r1) else r2).head(10)[::-1]
    plt.figure(figsize=(8, 4)); plt.barh(top.Term.str[:55], -np.log10(top["Adjusted P-value"]), color=np.where(top.lubrication_related, "tab:red", "tab:gray"))
    plt.xlabel("-log10(adj. p)"); plt.title("Pathways (red = lubrication-related)"); plt.tight_layout(); plt.savefig(FIG / "pathway_plot.png", dpi=200); plt.close()
except Exception as e:
    print("\nEnrichr unreachable (internet needed):", str(e)[:100])
    print("Paste results/coexpressed_symbols.txt and results/deg_up_symbols.txt into https://maayanlab.cloud/Enrichr/ (GO BP 2023, Reactome 2022, KEGG 2021).")
