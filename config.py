"""Shared settings. Change parameters ONLY here.
Project: Lubrication-Associated Stable Biomarker Discovery (GSE283079, knee OA synovium) - 6-model version."""
from pathlib import Path
import warnings
import matplotlib
matplotlib.use("Agg")
warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data" / "GSE283079_gene_count_RNAseq.txt"
EXT = ROOT / "data" / "external"
OUT = ROOT / "results"; FIG = OUT / "figures"
OUT.mkdir(exist_ok=True); FIG.mkdir(exist_ok=True)

SEED = 42
MIN_COUNT, MIN_SAMPLES = 10, 5          # keep genes with >=10 counts in >=5 samples
PADJ, LFC = 0.05, 1.0                   # DEG thresholds
N_VARIABLE = 2000                       # label-free filter: top-variance genes
CV_SPLITS, CV_REPEATS = 5, 10           # 5-fold x 10 repeats = 50 training sets
TOP_K = 30                              # rank-based models: top-K genes count as "selected"
FREQ_THR = 0.5                          # main stability threshold
THRESHOLDS = [0.4, 0.5, 0.6, 0.7]       # threshold sensitivity analysis
MODELS = ["LASSO", "ElasticNet", "SVM-RFE", "RF", "GradBoost", "Boruta"]
MIN_MODELS = 4                          # consensus: stable in >=4 of 6 models (alt. 3/6 reported too)
BORUTA_ITER, BORUTA_PERC, BORUTA_ALPHA = 100, 90, 0.05

# nested CV (lighter settings: Boruta is expensive)
NESTED_OUTER = (5, 2)                   # 5-fold x 2 repeats
NESTED_INNER_SPLITS = 4
NESTED_BORUTA_ITER = 50

# Lubrication gene groups (chosen from literature, before looking at the data)
LUB_GROUPS = {
    "production": ["PRG4", "HAS1", "HAS2", "HAS3", "CD44"],
    "enzyme":     ["MMP1", "MMP3", "MMP13", "HYAL1", "HYAL2"],
    "tryptase":   ["TPSAB1", "TPSB2"],              # kept separate (mast cell; cleaves PRG4)
}
LUB_ALL = [g for v in LUB_GROUPS.values() for g in v]
LUB_KEYWORDS = ["hyaluron", "glycosaminoglycan", "proteoglycan", "extracellular matrix", "collagen",
                "metalloproteinase", "lubric", "cartilage", "connective tissue", "mast cell"]

# Marker sets for the marker-score association (NOT deconvolution)
MARKERS = {
    "fibroblast": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "THY1", "PDPN"],
    "macrophage": ["CD68", "CD163", "MRC1", "CSF1R", "MS4A4A"],
    "T_cell":     ["CD3D", "CD3E", "CD2", "TRAC"],
    "B_plasma":   ["MS4A1", "CD79A", "MZB1", "JCHAIN"],
    "endothelial":["PECAM1", "VWF", "CDH5", "CLDN5"],
    "mast":       ["TPSAB1", "TPSB2", "CPA3", "KIT"],
}

# External validation (never used for selection)
EXTERNAL = {
    "GSE89408":  dict(tissue="synovium", counts=EXT / "GSE89408_raw_counts_GRCh38.p13_NCBI.tsv.gz",
                      series=[EXT / "GSE89408_series_matrix.txt.gz"],
                      case=r"osteoarthritis", control=r"disease: normal|healthy"),
    "GSE114007": dict(tissue="cartilage", counts=EXT / "GSE114007_raw_counts_GRCh38.p13_NCBI.tsv.gz",
                      series=[EXT / "GSE114007-GPL11154_series_matrix.txt.gz", EXT / "GSE114007-GPL18573_series_matrix.txt.gz"],
                      case=r"^oa_", control=r"normal"),
}
GENE_INFO = EXT / "Homo_sapiens.gene_info.gz"
