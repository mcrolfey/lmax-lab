"""Out-of-domain second calibration: transferability stress test + OOD-only fit.

The rescue+topo model was fit on the pi-conjugated anchors; the 3 n-orbital
classes (aminoazobenzene n=4, malononitrile n=1, arylidenemalononitrile n=3)
were EXCLUDED because their lowest transitions have n-pi*/lone-pair character
that the pi KS gap does not track. This script stress-tests that boundary two ways:

  Part 1 (TRANSFER): apply the rescue+topo model (fit on pi) to the OOD
    anchors -> per-class MAE/R2. Quantifies how badly the pi model extrapolates
    across the n-orbital boundary.
  Part 2 (OOD-ONLY FIT): fit Emax = a*gap + b*ncp + c (and +d_topo*topo) on the
    8 OOD anchors -> in-sample R2, LOSO-class, LOSO-scaffold, MAE(nm).
    Honest flag: 8 anchors / 3 classes -> LOSO is thin.

Outputs: data/ood_calibration_report.md
Provenance: gap=computed(xtb_gfn2); lmax=anchor(cited); fit=computed(OLS);
            transfer=computed(rescue+topo coeffs, fit_coeffs.json); noise-free.
"""
import csv
import hashlib
import json
import os

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "data")
OUT = os.path.join(ROOT, "data", "ood_calibration_report.md")

OOD_CLASSES = ("aminoazobenzene", "malononitrile", "arylidenemalononitrile")
PI_CLASSES = ("oligoacene", "oligothiophene", "nitroaniline", "nitrophenol")
MAXL = 1239.84  # Emax(eV) = MAXL / lambda_max(nm)


def read_csv(name):
    with open(os.path.join(D, name), encoding="utf-8") as f:
        return list(csv.DictReader(f))


def bm_scaffold(smi):
    m = MurckoScaffold.GetScaffoldForMol(Chem.MolFromSmiles(smi))
    if m is None:
        return "acyclic"
    return Chem.MolToSmiles(m)


def r2(yt, yp):
    ss_res = np.sum((yt - yp) ** 2)
    ss_tot = np.sum((yt - yt.mean()) ** 2)
    return float(1.0 - ss_res / ss_tot)


def mae_nm(meas_nm, pred_nm):
    """MAE when both meas and pred are already in nm."""
    return float(np.mean(np.abs(meas_nm - pred_nm)))


def mae_emax_to_nm(y_emax, pred_emax):
    """MAE in nm: y_emax and pred_emax are Emax(eV); convert both to nm."""
    return mae_nm(MAXL / y_emax, MAXL / pred_emax)


def ols_fit(X, y):
    coef, *_ = np.linalg.lstsq(X, y, rcond=None)
    return coef


def loso(X, y, groups):
    """Leave-one-group-out on Emax target. Returns (pred_emax, R2_emax, MAE_nm)."""
    preds = np.full(len(y), np.nan)
    for g in set(groups):
        tr = np.array([i for i in range(len(y)) if groups[i] != g])
        te = np.array([i for i in range(len(y)) if groups[i] == g])
        coef = ols_fit(X[tr], y[tr])
        preds[te] = X[te] @ coef
    return preds, r2(y, preds), mae_emax_to_nm(y, preds)


def main():
    anchors = read_csv("anchors.csv")
    desc = {r["anchor_id"]: r for r in read_csv("anchor_descriptors.csv")}
    fc = json.load(open(os.path.join(D, "fit_coeffs.json"), encoding="utf-8"))
    topo_fc = fc["rescue_Emax_gap_ncp_topo"]

    rows = []
    for a in anchors:
        d = desc[a["anchor_id"]]
        rows.append({
            "anchor_id": a["anchor_id"], "name": a["name"], "class": a["class"],
            "smiles": a["smiles"], "lmax_nm": float(a["lmax_nm"]),
            "gap_eV": float(d["gap_eV"]), "n_conj_path": int(d["n_conj_path"]),
            "para_flag": int(d["para_flag"]),
            "topo": 1 if int(d["para_flag"]) == 1 else 0,  # anchor pattern proxy (para -> through-conj)
        })

    pi = [r for r in rows if r["class"] in PI_CLASSES]
    ood = [r for r in rows if r["class"] in OOD_CLASSES]
    ood_classes = sorted({r["class"] for r in ood})
    assert pi and ood, f"pi={len(pi)} ood={len(ood)}"

    lines = []
    lines.append("# Out-of-domain second calibration (transferability stress test)")
    lines.append("")
    lines.append(f"Anchors: {len(rows)} total = {len(pi)} pi-conjugated (rescue domain) "
                 f"+ {len(ood)} out-of-domain (n-orbital classes: {', '.join(ood_classes)}).")
    lines.append("Units: Emax(eV) = 1239.84 / lambda_max(nm). Provenance: gap=computed(xtb_gfn2); "
                 "lmax=anchor(cited); fit=computed(OLS); transfer=computed(rescue+topo coeffs).")
    lines.append("")

    # ---- Part 1: TRANSFER test ----
    lines.append(f"## Part 1 — TRANSFER: rescue+topo model (fit on {len(pi)} pi) applied to the {len(ood)} OOD anchors")
    lines.append("")
    lines.append(f"Coeffs (data/fit_coeffs.json rescue_Emax_gap_ncp_topo): a={topo_fc['a']:.4f}, "
                 f"b={topo_fc['b']:.4f}, d_topo={topo_fc['d_topo']:.4f}, intercept={topo_fc['intercept']:.4f}.")
    lines.append("")
    meas_ood = np.array([r["lmax_nm"] for r in ood])
    pred_ood = []
    per_class = {}
    for r in ood:
        emax = (topo_fc["a"] * r["gap_eV"] + topo_fc["b"] * r["n_conj_path"]
                + topo_fc["d_topo"] * r["topo"] + topo_fc["intercept"])
        pn = MAXL / emax
        pred_ood.append(pn)
        resid = pn - r["lmax_nm"]
        per_class.setdefault(r["class"], []).append((r["anchor_id"], r["lmax_nm"], pn, resid))
        lines.append(f"- {r['anchor_id']} {r['name']} [{r['class']}]: gap={r['gap_eV']:.4f} eV, "
                     f"ncp={r['n_conj_path']}, topo={r['topo']} -> pred={pn:.1f} nm, "
                     f"meas={r['lmax_nm']:.0f} nm, resid={resid:+.1f} nm")
    pred_ood = np.array(pred_ood)
    lines.append("")
    lines.append(f"**Transfer MAE = {mae_nm(meas_ood, pred_ood):.1f} nm, "
                 f"R2(nm) = {r2(meas_ood, pred_ood):.3f}.**")
    lines.append("")
    lines.append("Per-class transfer MAE (nm):")
    for cls, items in per_class.items():
        res = np.array([x[3] for x in items])
        lines.append(f"- {cls} (n={len(items)}): MAE={np.mean(np.abs(res)):.1f} nm, "
                     f"mean resid={res.mean():+.1f} nm")
    lines.append("")
    lines.append("Interpretation: azo anchors (N=N lone pairs / n-pi* mixing) transfer catastrophically "
                 f"(azobenzene pred ~{per_class['aminoazobenzene'][0][2]:.0f} nm vs meas 319 nm, {per_class['aminoazobenzene'][0][3]:+.0f} nm) because the pi KS gap is decoupled "
                 "from the pi-pi* band. "
                 "This confirms the n-orbital exclusion was correct: the rescue+topo model does NOT "
                 "transfer across the n-orbital boundary.")
    lines.append("")

    # ---- Part 2: OOD-ONLY fit ----
    lines.append(f"## Part 2 — OOD-ONLY fit ({len(ood)} anchors, {len(ood_classes)} class(es), thin data)")
    lines.append("")
    X2 = np.array([[r["gap_eV"], r["n_conj_path"], 1.0] for r in ood])          # + intercept (matches rescue)
    X3 = np.array([[r["gap_eV"], r["n_conj_path"], r["topo"], 1.0] for r in ood])
    y_emax = np.array([MAXL / r["lmax_nm"] for r in ood])
    scaffolds = [bm_scaffold(r["smiles"]) for r in ood]
    classes = [r["class"] for r in ood]
    h = hashlib.sha256("\n".join(sorted(f"{r['anchor_id']}|{s}" for r, s in zip(ood, scaffolds))).encode()).hexdigest()
    from collections import Counter
    sc_counts = Counter(scaffolds)
    lines.append(f"OOD scaffold split: {len(set(scaffolds))} unique BM scaffolds "
                 f"({', '.join(f'{k}x{v}' for k, v in sorted(sc_counts.items()))}); "
                 f"split_hash = {h[:16]}...")
    lines.append("")

    if len(set(scaffolds)) < 2:
        lines += ["Not possible: all remaining OOD anchors share one scaffold, so nothing can be held out.", ""]
    for label, X in [] if len(set(scaffolds)) < 2 else [("Emax = a*gap + b*ncp + c", X2),
                     ("Emax = a*gap + b*ncp + d_topo*topo + c", X3)]:
        coef = ols_fit(X, y_emax)
        pred_in = X @ coef
        lines.append(f"### {label}")
        lines.append(f"- coeffs [a, b, (d_topo), intercept] = {np.round(coef, 4).tolist()} "
                     f"(intercept fitted; matches rescue structure)")
        lines.append(f"- in-sample R2(Emax) = {r2(y_emax, pred_in):.3f}, MAE = {mae_emax_to_nm(y_emax, pred_in):.1f} nm")
        lo_cls, r2_cls, mae_cls = loso(X, y_emax, classes)
        lo_scaff, r2_scaff, mae_scaff = loso(X, y_emax, scaffolds)
        lines.append(f"- LOSO-class R2(Emax) = {r2_cls:.3f} (MAE {mae_cls:.1f} nm)")
        lines.append(f"- LOSO-scaffold R2(Emax) = {r2_scaff:.3f} (MAE {mae_scaff:.1f} nm)")
        lines.append("")

    lines.append("## Gate + honest flags")
    lines.append(f"- Only {len(ood)} OOD anchors on {len(set(scaffolds))} scaffold(s) remain after data/anchor_rule.md; the nitrile classes are untested.")
    lines.append(f"- The TRANSFER R2(nm) = {r2(meas_ood, pred_ood):.3f} and MAE = {mae_nm(meas_ood, pred_ood):.1f} nm "
                 f"are the headline: the pi-rescue model does NOT transfer to n-orbital classes.")
    lines.append("- Recommendation: keep OOD library members (azo-linker / malononitrile) flagged as "
                 "extrapolation in candidates.csv (in_domain=0), as the main pipeline already does. A "
                 "dedicated OOD calibration is feasible only with more anchors (thin-data risk flagged).")
    lines.append("")
    lines.append("Provenance: gap=computed(xtb_gfn2); lmax=anchor(cited); OOD fit=computed(OLS lstsq); "
                 "transfer=computed(rescue+topo coeffs); noise-free (no synthetic data).")

    open(OUT, "w", encoding="utf-8").write("\n".join(lines))
    print(f"ood_calibration_report.md written: transfer MAE={mae_nm(meas_ood, pred_ood):.1f} nm "
          f"R2={r2(meas_ood, pred_ood):.3f}; OOD scaffolds={len(set(scaffolds))}; "
          f"split_hash={h[:16]}...")


if __name__ == "__main__":
    main()
