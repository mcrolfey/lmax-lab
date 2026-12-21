"""Rescue test for calibration gate: does adding n_conj / class terms recover LOSO R2 >= 0.85?"""
import csv, os, sys
import numpy as np
from sklearn.linear_model import LinearRegression
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from enumerate_library import conj_path_size
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
rows = [r for r in csv.DictReader(open(os.path.join(ROOT, "data", "anchors.csv"))) if r["gap_eV_xtb"] != ""]
gap = np.array([float(r["gap_eV_xtb"]) for r in rows])
lmax = np.array([float(r["lmax_nm"]) for r in rows])
Emax = 1239.84 / lmax
cls = np.array([r["class"] for r in rows])
names = [r["name"] for r in rows]
ncp = np.array([conj_path_size(Chem.MolFromSmiles(r["smiles"])) for r in rows], dtype=float)

def r2(y, yhat):
    return 1 - np.sum((y - yhat)**2) / np.sum((y - y.mean())**2)

def loso(X, y, classes, exclude=None):
    keep = [i for i in range(len(y)) if exclude is None or not exclude[i]]
    Xk, yk, ck = X[keep], y[keep], classes[keep]
    pred = np.zeros(len(yk))
    for c in sorted(set(ck)):
        tr = ck != c; te = ~tr
        m = LinearRegression().fit(Xk[tr], yk[tr])
        pred[te] = m.predict(Xk[te])
    return r2(yk, pred), float(np.mean(np.abs(yk - pred)))

def feats(*cols):
    return np.column_stack(cols)

DONOR = np.array([1.0 if any(t in r["smiles"] for t in ("Nc1","CN(C)","CCN","Oc1")) else 0.0 for r in rows])
ACCEPT = np.array([1.0 if any(t in r["smiles"] for t in ("[N+](=O)","C#N","C(=O)O","N=N")) else 0.0 for r in rows])

tests = {
    "lmax~gap": feats(gap[:, None]),
    "Emax~gap": feats(gap[:, None]),
    "lmax~gap+ncp": feats(gap[:, None], ncp[:, None]),
    "Emax~gap+ncp": feats(gap[:, None], ncp[:, None]),
    "Emax~gap+ncp+D+A": feats(gap[:, None], ncp[:, None], DONOR, ACCEPT),
    "Emax~1/ncp": feats((1.0/ncp)[:, None]),
    "Emax~gap+1/ncp": feats(gap[:, None], (1.0/ncp)[:, None]),
    "lmax~gap+ncp+D+A": feats(gap[:, None], ncp[:, None], DONOR, ACCEPT),
}
EXCL = (cls == "aminoazobenzene") | (cls == "malononitrile") | (cls == "arylidenemalononitrile")
tests["Emax~gap+ncp excl-azo/nitrile"] = feats(gap[:, None], ncp[:, None])
print("=== all 21 anchors ===")
for k, X in tests.items():
    r2v, maei = loso(X, lmax if k.startswith("lmax") else Emax, cls)
    print(f"{k:42s} R2={r2v:.4f}")
print("=== exclude azo + malononitrile classes (n-orbital systems), n=%d ===" % int((~EXCL).sum()))
for k, X in tests.items():
    y = lmax if k.startswith("lmax") else Emax
    if "excl" in k:
        r2v, maev = loso(feats(gap[~EXCL, None], ncp[~EXCL, None]), y[~EXCL], cls[~EXCL])
    else:
        r2v, maev = loso(X, y, cls)
    mae_nm = maev if k.startswith("lmax") else float(np.mean(np.abs(lmax[~EXCL] - 1239.84/np.clip(y[~EXCL] + (0,), 1e-6, None))))
    print(f"{k:42s} R2={r2v:.4f}")

# also: per-class intercept model (class fixed effects, shared slope on gap)
def loso_fixed(y, X_base, c):
    keep = [i for i in range(len(y))]
    pred = np.zeros(len(y))
    for cc in sorted(set(c)):
        tr = c != cc; te = ~tr
        # shared slope from pooled fit, per-class intercept
        m = LinearRegression().fit(np.column_stack([X_base[tr], tr.astype(float)]), y[tr])
        pred[te] = m.predict(np.column_stack([X_base[te], te.astype(float)]))[:, -0] if False else m.coef_[0]*X_base[te] + m.coef_[-1]
    return r2(y, pred)
print("=== fixed-effects (class intercept + shared gap slope), all anchors ===")
print(f"Emax: R2={loso_fixed(Emax, gap[:, None], cls):.4f}")
print(f"lmax: R2={loso_fixed(lmax, gap[:, None], cls):.4f}")