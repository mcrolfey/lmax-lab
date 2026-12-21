"""Last-ditch: nonlinear forms on ALL 21 anchors (no subset selection), BM-scaffold LOSO."""
import csv, os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import numpy as np
from sklearn.linear_model import LinearRegression
from sklearn.preprocessing import PolynomialFeatures
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold
rows = [r for r in csv.DictReader(open(os.path.join(ROOT, "data", "anchors.csv"))) if r["gap_eV_xtb"] != ""]
gap = np.array([float(r["gap_eV_xtb"]) for r in rows])
lmax = np.array([float(r["lmax_nm"]) for r in rows])
Emax = 1239.84 / lmax
scaf = [MurckoScaffold.MurckoScaffoldSmilesFromSmiles(r["smiles"]) for r in rows]
ncp = []
for r in rows:
    from enumerate_library import conj_path_size
    ncp.append(conj_path_size(Chem.MolFromSmiles(r["smiles"])))
ncp = np.array(ncp, float)
def r2(y, p): return 1 - np.sum((y - p) ** 2) / np.sum((y - y.mean()) ** 2)
def loso(X, y, c):
    pred = np.zeros(len(y))
    for g in set(c):
        tr = np.array([k != g for k in c]); te = ~tr
        m = LinearRegression().fit(X[tr], y[tr]); pred[te] = m.predict(X[te])
    return r2(y, pred), float(np.mean(np.abs(y - pred)))
tests = {}
for deg in (2, 3):
    X = PolynomialFeatures(deg).fit_transform(gap[:, None])
    tests[f"Emax poly{deg}(gap)"] = (X, Emax)
    tests[f"lmax poly{deg}(gap)"] = (X, lmax)
tests["Emax gap+ncp+gap*ncp"] = (np.column_stack([gap, ncp, gap * ncp]), Emax)
tests["Emax 1/(gap)+ncp"] = (np.column_stack([1.0 / gap, ncp]), Emax)
for k, (X, y) in tests.items():
    r1, m1 = loso(X, y, scaf)
    mae_nm = float(np.mean(np.abs(lmax - 1239.84 / np.clip(y, 1e-9, None))))
    print(f"{k:24s} scaffLOSO R2={r1:.3f}  (y-space MAE={m1:.3f}, lmax MAE={mae_nm:.1f} nm)")