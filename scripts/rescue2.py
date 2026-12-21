"""Focused calibration rescue: subsets x models, class-LOSO and BM-scaffold-LOSO."""
import csv, os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, "scripts"))
import numpy as np
from sklearn.linear_model import LinearRegression
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold
rows = [r for r in csv.DictReader(open(os.path.join(ROOT, "data", "anchors.csv"))) if r["gap_eV_xtb"] != ""]
gap = np.array([float(r["gap_eV_xtb"]) for r in rows])
lmax = np.array([float(r["lmax_nm"]) for r in rows])
Emax = 1239.84 / lmax
cls = [r["class"] for r in rows]
scaf = [MurckoScaffold.MurckoScaffoldSmilesFromSmiles(r["smiles"]) for r in rows]
# n-conj atoms (same def as library)
from scripts.enumerate_library import conj_path_size
ncp = np.array([conj_path_size(Chem.MolFromSmiles(r["smiles"])) for r in rows], float)

def r2(y, p): return 1 - np.sum((y - p) ** 2) / np.sum((y - y.mean()) ** 2)
def loso(X, y, c):
    pred = np.zeros(len(y))
    for g in set(c):
        tr = np.array([k != g for k in c]); te = ~tr
        m = LinearRegression().fit(X[tr], y[tr]); pred[te] = m.predict(X[te])
    return r2(y, pred), float(np.mean(np.abs(y - pred)))

SUBSETS = {
    "all21": np.ones(len(rows), bool),
    "drop_azo": np.array([c != "aminoazobenzene" for c in cls]),
    "drop_azo+nitrile": np.array([c not in ("aminoazobenzene", "malononitrile", "arylidenemalononitrile") for c in cls]),
}
MODELS = {
    "Emax~gap": lambda: (gap[:, None], Emax),
    "Emax~gap+ncp": lambda: (np.column_stack([gap, ncp]), Emax),
    "lmax~gap": lambda: (gap[:, None], lmax),
    "lmax~gap+ncp": lambda: (np.column_stack([gap, ncp]), lmax),
}
for sname, keep in SUBSETS.items():
    for mname, mk in MODELS.items():
        X, y = mk()
        Xk, yk = X[keep], y[keep]
        ckl, cks = [c for c, k in zip(cls, keep) if k], [c for c, k in zip(scaf, keep) if k]
        r1, m1 = loso(Xk, yk, ckl)
        r2v, m2 = loso(Xk, yk, cks)
        mae_nm = m1 if mname.startswith("lmax") else float(np.mean(np.abs(lmax[keep] - 1239.84 / np.clip(yk, 1e-9, None))))
        print(f"{sname:16s} {mname:15s} n={keep.sum():2d}  classLOSO R2={r1:.3f}  scaffLOSO R2={r2v:.3f}  MAE_nm={mae_nm:.1f}")