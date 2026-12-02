"""Step 7: external validation of the consensus panel on GSE89408 (synovium) and GSE114007 (cartilage).
Discovery data fixes the model; external data is never used for gene selection. 4 scaling strategies + bootstrap CI."""
import gzip, re, collections
import pandas as pd, numpy as np
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score
from config import *
from utils import *

def series_meta(files):
    rows = {}
    for f in files:
        d = collections.defaultdict(list)
        for l in gzip.open(f, "rt"):
            if l.startswith(("!Sample_geo_accession", "!Sample_title", "!Sample_characteristics_ch1")):
                p = [x.strip('"') for x in l.rstrip("\n").split("\t")]; d[p[0]].append(p[1:])
        for i, g in enumerate(d["!Sample_geo_accession"][0]):
            rows[g] = (d["!Sample_title"][0][i] + " | " + " | ".join(r[i] for r in d["!Sample_characteristics_ch1"])).lower()
    return pd.Series(rows)

gi = pd.read_csv(GENE_INFO, sep="\t", usecols=["GeneID", "Symbol"], dtype={"GeneID": str}).drop_duplicates("GeneID").set_index("GeneID").Symbol
Xd, yd, _ = load_discovery(); Xd = by_symbol(Xd)
stab = pd.read_csv(OUT / "stable_biomarkers.csv", index_col=0)
rng = np.random.RandomState(SEED)

def boot_ci(y, s, n=2000):
    a = []
    for _ in range(n):
        i = rng.randint(0, len(y), len(y))
        if len(set(y[i])) == 2: a.append(roc_auc_score(y[i], s[i]))
    return np.percentile(a, [2.5, 97.5])

rows, per_gene = [], []
for name, cfg in EXTERNAL.items():
    meta = series_meta(cfg["series"])
    cnt = pd.read_csv(cfg["counts"], sep="\t", index_col=0); cnt.index = cnt.index.astype(str)
    cnt = cnt.loc[cnt.index.isin(gi.index)]; cnt.index = gi.loc[cnt.index].values
    cnt = cnt.groupby(level=0).sum()
    lab = {}
    for g in cnt.columns:
        t = meta.get(g, "")
        is_c, is_o = re.search(cfg["control"], t), re.search(cfg["case"], t)
        if is_c and not is_o: lab[g] = 0
        elif is_o and not is_c: lab[g] = 1
    lab = pd.Series(lab); Xe = log_cpm(cnt[lab.index]).T; ye = lab.values
    panel = [g for g in stab.symbol.unique() if g in Xe.columns and g in Xd.columns]
    print(f"{name} ({cfg['tissue']}): OA={int(ye.sum())} control={int((1-ye).sum())} | panel genes present: {len(panel)}/{stab.symbol.nunique()}")
    Xt, Xv = Xd[panel], Xe[panel]; sign = np.where([roc_auc_score(yd, Xt[g]) >= .5 for g in panel], 1, -1)
    lr = LogisticRegression(C=0.1, class_weight="balanced", max_iter=2000)
    sc0 = StandardScaler().fit(Xt)
    scores = {}
    scores["A_train_scaler"] = lr.fit(sc0.transform(Xt), yd).predict_proba(sc0.transform(Xv))[:, 1]
    scores["B_within_set_z"] = lr.fit(sc0.transform(Xt), yd).predict_proba(((Xv - Xv.mean()) / Xv.std()).values)[:, 1]
    rk = lambda D: D.rank(pct=True)
    scB = StandardScaler().fit(rk(Xt)); scores["C_rank"] = lr.fit(scB.transform(rk(Xt)), yd).predict_proba(scB.transform(rk(Xv)))[:, 1]
    scores["D_signature(param-free)"] = (((Xv - Xv.mean()) / Xv.std()).values * sign).mean(axis=1)
    for k, s in scores.items():
        lo, hi = boot_ci(ye, s); rows.append((name, cfg["tissue"], k, len(panel), roc_auc_score(ye, s), lo, hi))
    for g, sg in zip(panel, sign):
        per_gene.append((name, g, roc_auc_score(ye, Xv[g]), "same" if (roc_auc_score(ye, Xv[g]) >= .5) == (sg == 1) else "opposite"))
E = pd.DataFrame(rows, columns=["cohort", "tissue", "strategy", "n_genes", "AUC", "CI_low", "CI_high"]); E.to_csv(OUT / "external_validation.csv", index=False)
pd.DataFrame(per_gene, columns=["cohort", "gene", "AUC_external(OA high=1)", "direction_vs_discovery"]).to_csv(OUT / "external_per_gene.csv", index=False)
print(E.round(3).to_string())
