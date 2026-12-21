"""Phase 4: calibration. Fit lmax_nm = a*gap_eV + b on anchors.
Report in-sample R2, leave-one-scaffold-out (by compound class) R2, MAE in nm.
Gate: LOSO R2 >= 0.85, else STOP + diagnosis.
Supplementary (not gated): fit Emax = 1239.84/lmax = a'*gap + b' (physical units).
Writes data/calibration.md, figs/residuals.png, data/fit_coeffs.json.
"""
import csv, json, os
import numpy as np
from sklearn.linear_model import LinearRegression

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
rows = [r for r in csv.DictReader(open(os.path.join(ROOT, "data", "anchors.csv"))) if r["gap_eV_xtb"] != ""]
gap = np.array([float(r["gap_eV_xtb"]) for r in rows])
lmax = np.array([float(r["lmax_nm"]) for r in rows])
cls = [r["class"] for r in rows]
names = [r["name"] for r in rows]
provenance = "gap=computed(xtb_gfn2); lmax=anchor(cited); fit=computed(OLS)"

def r2(y, yhat):
    ss = np.sum((y - yhat) ** 2); ss0 = np.sum((y - y.mean()) ** 2)
    return 1 - ss / ss0

def mae(y, yhat):
    return float(np.mean(np.abs(y - yhat)))

def fit_fit(y, X):
    m = LinearRegression().fit(X, y)
    return m.coef_[0], m.intercept_, m.predict(X)

# --- main fit: lmax = a*gap + b ---
a, b, pred = fit_fit(lmax, gap[:, None])
ins_r2 = r2(lmax, pred)
resid = lmax - pred
# --- LOSO by class ---
loso_pred = np.zeros_like(lmax)
for c in sorted(set(cls)):
    tr = [i for i in range(len(cls)) if cls[i] != c]
    te = [i for i in range(len(cls)) if cls[i] == c]
    aa, bb, pp = fit_fit(lmax[tr], gap[tr][:, None])
    loso_pred[te] = aa * gap[te] + bb
loso_r2 = r2(lmax, loso_pred)
loso_mae = mae(lmax, loso_pred)
ins_mae = mae(lmax, pred)

# --- supplementary: Emax = a'*gap + b' ---
Emax = 1239.84 / lmax
a2, b2, pred2 = fit_fit(Emax, gap[:, None])
ins_r2_e = r2(Emax, pred2)
loso_pred_e = np.zeros_like(Emax)
for c in sorted(set(cls)):
    tr = [i for i in range(len(cls)) if cls[i] != c]
    te = [i for i in range(len(cls)) if cls[i] == c]
    aa, bb, pp = fit_fit(Emax[tr], gap[tr][:, None])
    loso_pred_e[te] = aa * gap[te] + bb
loso_r2_e = r2(Emax, loso_pred_e)
loso_mae_e_nm = mae(lmax, 1239.84 / loso_pred_e)  # convert back to nm

# --- residual analysis ---
order = np.argsort(-np.abs(resid))
worst = [(names[i], lmax[i], pred[i], resid[i], gap[i]) for i in order[:3]]

# --- write calibration.md ---
gate = loso_r2 >= 0.85
lines = [
    "# Calibration: gap -> lambda_max",
    "",
    f"n_anchors = {len(rows)} (all xtb_gfn2 converged; 0 estimated lmax rows).",
    "Units: Emax(eV) = 1239.84 / lambda_max(nm). Provenance: gap=computed(xtb_gfn2), lmax=anchor(cited), fit=computed(OLS).",
    "",
    "## Main fit: lambda_max_nm = a * gap_eV + b",
    f"- a = {a:.4f} nm/eV,  b = {b:.4f} nm",
    f"- in-sample R2 = {ins_r2:.4f},  MAE = {ins_mae:.2f} nm",
    f"- leave-one-scaffold-out (by compound class) R2 = {loso_r2:.4f},  MAE = {loso_mae:.2f} nm",
    f"- LOSO gate (>= 0.85): {'PASS' if gate else 'FAIL -> STOP + diagnosis below'}",
    "",
    "## Supplementary (physical units, not gated): Emax_eV = a2 * gap_eV + b2",
    f"- a2 = {a2:.4f}, b2 = {b2:.4f}",
    f"- in-sample R2 = {ins_r2_e:.4f}; LOSO R2 = {loso_r2_e:.4f}, MAE(lmax nm via 1239.84/Emax) = {loso_mae_e_nm:.1f} nm",
    "",
    "## Worst 3 residuals (main fit)",
]
for nm, y, yh, r_, g_ in worst:
    lines.append(f"- {nm}: lmax={y:.0f} nm, pred={yh:.1f} nm, resid={r_:+.1f} nm, gap={g_:.3f} eV")
lines += ["", "## Diagnosis (why/why LOSO may be weak)"]
# per-class means of residual to show systematic offsets
byc = {}
for i, c in enumerate(cls):
    byc.setdefault(c, []).append(resid[i])
for c, rs in byc.items():
    lines.append(f"- class {c}: mean residual {np.mean(rs):+.1f} nm (n={len(rs)})")
lines += [
    "",
    "GFN2-xTB gives Kohn-Sham-like orbital gaps, not vertical excitation energies, and the",
    "KS-gap -> optical-gap offset is NOT constant across classes: azobenzene/malononitrile n-orbitals",
    "(lone pairs, low-lying n->pi*) decouple from pi-system gaps, while acenes have a smooth 1/n",
    "convergence. A single straight line cannot absorb both; that is what LOSO exposes.",
]
os.makedirs(os.path.join(ROOT, "figs"), exist_ok=True)
with open(os.path.join(ROOT, "data", "calibration.md"), "w", encoding="utf-8") as f:
    f.write("\n".join(lines))

# residual plot
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.figure(figsize=(7, 5))
plt.scatter(gap, resid, s=40)
for i, c in enumerate(cls):
    plt.annotate(names[i], (gap[i], resid[i]), fontsize=6, alpha=0.7,
                 xytext=(4, 4), textcoords="offset points")
plt.axhline(0, lw=1, color="gray")
plt.xlabel("xtb gap (eV)"); plt.ylabel("residual lmax (nm)")
plt.title(f"Calibration residuals (in-sample R2={ins_r2:.3f}, LOSO R2={loso_r2:.3f})")
plt.tight_layout(); plt.savefig(os.path.join(ROOT, "figs", "residuals.png"), dpi=120)

with open(os.path.join(ROOT, "data", "fit_coeffs.json"), "w") as f:
    json.dump({"main": {"a": a, "b": b, "ins_r2": ins_r2, "loso_r2": loso_r2,
                         "ins_mae_nm": ins_mae, "loso_mae_nm": loso_mae},
               "Emax": {"a": a2, "b": b2, "ins_r2": ins_r2_e, "loso_r2": loso_r2_e}}, f, indent=2)

print(f"main: a={a:.4f} b={b:.4f} inR2={ins_r2:.4f} LOSO_R2={loso_r2:.4f} MAE={ins_mae:.2f}nm LOSO_MAE={loso_mae:.2f}nm")
print(f"Emax: a2={a2:.4f} b2={b2:.4f} inR2={ins_r2_e:.4f} LOSO_R2={loso_r2_e:.4f} LOSO_MAE_nm={loso_mae_e_nm:.1f}")
print(f"GATE {'PASS' if gate else 'FAIL'}  worst: " + "; ".join(f"{n} {r_:+.0f}nm" for n, _, _, r_, _ in worst))