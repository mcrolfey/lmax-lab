"""H3 topology-term test: does adding a para/through-conjugation resonance term to the
rescue calibration improve scaffold-LOSO and flip the H3 matched-pair ordering?

Rescue model (operative): Emax = a*gap + b*ncp + c   (pi anchors, data/fit_coeffs.json)
Test model:              Emax = a*gap + b*ncp + d*topo + e

topo_resonance = 1 if the donor+acceptor sit on the same aromatic ring in a
THROUGH-conjugation position (para / ortho / alpha / para-like -> quinoid resonance
possible), else 0 (meta = cross-conjugated, or fused / no same-ring donor-acceptor pair).
Anchors: topo = para_flag (data/anchor_descriptors.csv).
Library: topo = 1 if pattern in (para, alpha,alpha, para-like) else 0 (matches h3_check.py).

Honest test: report OLS coefficients + t-stats, in-sample R2, scaffold-LOSO R2 (Emax AND
nm space), MAE, class-LOSO for current vs +topo; and the H3 matched-pair shift with each.
Writes data/topology_h3_report.md; appends rescue_Emax_gap_ncp_topo to fit_coeffs.json.
"""
import collections
import csv
import json
import os
import sys

import numpy as np
from scipy import stats
from sklearn.linear_model import LinearRegression
from rdkit import Chem, RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold
RDLogger.DisableLog("rdApp.*")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from enumerate_library import conj_path_size

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "data")
OUT = os.path.join(ROOT, "data", "topology_h3_report.md")
PARA_PATTERNS = ("para", "alpha,alpha", "para-like")
EXCL = {"aminoazobenzene", "malononitrile", "arylidenemalononitrile"}
OOD_LINKERS = {"azo"}
OOD_ACCEPTORS = {"malononitrile"}


def r2(y, p):
    ss_res = np.sum((y - p) ** 2)
    ss_tot = np.sum((y - y.mean()) ** 2)
    return float(1.0 - ss_res / ss_tot)


def mae(y, p):
    return float(np.mean(np.abs(y - p)))


def loso_pred(X, y, groups):
    pred = np.zeros(len(y))
    for g in set(groups):
        tr = np.array([k != g for k in groups])
        te = ~tr
        m = LinearRegression().fit(X[tr], y[tr])
        pred[te] = m.predict(X[te])
    return pred


def ols_tstats(X, y):
    coef, *_ = np.linalg.lstsq(X, y, rcond=None)
    pred = X @ coef
    resid = y - pred
    n, p = X.shape
    df = n - p
    sigma2 = np.sum(resid ** 2) / df
    se = np.sqrt(sigma2 * np.diag(np.linalg.pinv(X.T @ X)))
    t = coef / se
    return coef, se, t, pred


def main():
    anchors = list(csv.DictReader(open(os.path.join(D, "anchors.csv"))))
    adesc = {r["anchor_id"]: r for r in csv.DictReader(open(os.path.join(D, "anchor_descriptors.csv")))}
    lib = list(csv.DictReader(open(os.path.join(D, "library.csv"))))
    gaps = {r["id"]: r for r in csv.DictReader(open(os.path.join(D, "gap.csv")))}
    fc = json.load(open(os.path.join(D, "fit_coeffs.json")))

    rows = [r for r in anchors if r["class"] not in EXCL and r["gap_eV_xtb"] != ""]
    gap = np.array([float(r["gap_eV_xtb"]) for r in rows])
    lmax = np.array([float(r["lmax_nm"]) for r in rows])
    Emax = 1239.84 / lmax
    ncp = np.array([conj_path_size(Chem.MolFromSmiles(r["smiles"])) for r in rows], float)
    topo = np.array([float(adesc[r["anchor_id"]]["para_flag"]) for r in rows])
    scaf = [MurckoScaffold.MurckoScaffoldSmilesFromSmiles(r["smiles"]) for r in rows]
    cls = [r["class"] for r in rows]
    names = [r["name"] for r in rows]

    one = np.ones(len(gap))
    X0 = np.column_stack([gap, ncp, one])           # current rescue
    X1 = np.column_stack([gap, ncp, topo, one])     # + topology

    coef0, se0, t0, pred0 = ols_tstats(X0, Emax)
    coef1, se1, t1, pred1 = ols_tstats(X1, Emax)
    t_crit = float(stats.t.ppf(0.975, len(Emax) - 4))  # two-sided 5%
    # pad current model with a zero topology coefficient so indexing matches
    c0f = np.array([coef0[0], coef0[1], 0.0, coef0[2]])
    c1f = coef1

    # LOSO (scaffold + class), Emax space
    p0s = loso_pred(X0, Emax, scaf); p1s = loso_pred(X1, Emax, scaf)
    p0c = loso_pred(X0, Emax, cls); p1c = loso_pred(X1, Emax, cls)
    rs0, rs1 = r2(Emax, p0s), r2(Emax, p1s)
    rms0, rms1 = mae(Emax, p0s), mae(Emax, p1s)
    rc0, rc1 = r2(Emax, p0c), r2(Emax, p1c)
    r2nm0 = r2(lmax, 1239.84 / p0s)   # nm-space LOSO (Emax pred -> nm)
    r2nm1 = r2(lmax, 1239.84 / p1s)
    r2in0, r2in1 = r2(Emax, pred0), r2(Emax, pred1)
    mae_nm0 = mae(lmax, 1239.84 / pred0)
    mae_nm1 = mae(lmax, 1239.84 / pred1)

    # H3 matched-pair test on library in-domain, both models
    indom = [r for r in lib if r["linker"] not in OOD_LINKERS and r["acceptor"] not in OOD_ACCEPTORS]

    def pred_lmax(r, coef):
        g = float(gaps[r["id"]]["gap_eV"]) if gaps.get(r["id"], {}).get("gap_eV") else float("nan")
        n = int(r["n_conj_path"])
        t = 1.0 if r["pattern"] in PARA_PATTERNS else 0.0
        e = coef[0] * g + coef[1] * n + coef[2] * t + coef[3]
        return 1239.84 / e

    def matched(coef):
        key = collections.defaultdict(dict)
        for r in indom:
            k = (r["core"], r["donor"], r["acceptor"], r["linker"])
            key[k][r["pattern"]] = pred_lmax(r, coef)
        diffs = [v["para"] - v["meta"] for v in key.values() if "para" in v and "meta" in v]
        return diffs

    d0 = matched(c0f)
    d1 = matched(c1f)

    # ---- report ----
    lines = [
        "# H3 topology-term test",
        "",
        "Rescue (operative): Emax = a*gap + b*ncp + c, pi anchors.",
        "Test:              Emax = a*gap + b*ncp + d*topo + e,  topo = para_flag (through-conjugation).",
        "",
        "## Coefficients (OLS, pi anchors)",
        "",
        "| model | a (gap) | b (ncp) | d (topo) | intercept | in R2 |",
        "|---|---|---|---|---|---|",
        f"| current (gap+ncp) | {coef0[0]:.4f} | {coef0[1]:.4f} | n/a | {coef0[2]:.4f} | {r2in0:.3f} |",
        f"| +topo | {coef1[0]:.4f} | {coef1[1]:.4f} | {coef1[2]:.4f} | {coef1[3]:.4f} | {r2in1:.3f} |",
        "",
        f"topology coefficient t-stat = {t1[2]:.2f} (df={len(gap)-4}); "
        f"current-model residual MAE = {mae_nm0:.1f} nm, +topo = {mae_nm1:.1f} nm.",
        "",
        "## LOSO comparison",
        "",
        "| model | scaffold-LOSO R2 (Emax) | scaffold-LOSO R2 (nm) | MAE (nm) | class-LOSO R2 |",
        "|---|---|---|---|---|",
        f"| current (gap+ncp) | {rs0:.3f} | {r2nm0:.3f} | {mae_nm0:.1f} | {rc0:.3f} |",
        f"| +topo | {rs1:.3f} | {r2nm1:.3f} | {mae_nm1:.1f} | {rc1:.3f} |",
        "",
        f"Gate (scaffold-LOSO >= 0.85): current {'PASS' if rs0 >= 0.85 else 'FAIL'}; "
        f"+topo {'PASS' if rs1 >= 0.85 else 'FAIL'}.",
        "",
        "## H3 matched-pair test (library in-domain, 85 pairs)",
        "",
        f"- current model: mean (para - meta) = {np.mean(d0):+.1f} nm; positive in {sum(1 for d in d0 if d > 0)}/{len(d0)}",
        f"- +topo model:   mean (para - meta) = {np.mean(d1):+.1f} nm; positive in {sum(1 for d in d1 if d > 0)}/{len(d1)}",
        "",
        "## Verdict",
        "",
    ]
    flip = np.mean(d1) > np.mean(d0)
    helps = rs1 > rs0
    verdict = []
    if helps:
        verdict.append(f"+topo IMPROVES scaffold-LOSO ({rs0:.3f} -> {rs1:.3f} Emax; {r2nm0:.3f} -> {r2nm1:.3f} nm).")
    else:
        verdict.append(f"+topo does NOT improve scaffold-LOSO ({rs0:.3f} -> {rs1:.3f} Emax).")
    if flip:
        verdict.append(f"+topo FLIPS H3 ordering (para-meta {np.mean(d0):+.1f} -> {np.mean(d1):+.1f} nm).")
    else:
        verdict.append(f"+topo does NOT flip H3 (para-meta {np.mean(d0):+.1f} -> {np.mean(d1):+.1f} nm).")
    verdict.append(f"topology coefficient t = {t1[2]:.2f} "
                   f"({'significant' if abs(t1[2]) > t_crit else 'NOT significant'} at |t|>{t_crit:.2f}, df={len(Emax) - 4}).")
    lines += verdict
    open(OUT, "w", encoding="utf-8").write("\n".join(lines))

    jk = [r2(Emax[k], loso_pred(X1[k], Emax[k], [s for s, u in zip(scaf, k) if u]))
          for k in (np.arange(len(Emax)) != i for i in range(len(Emax)))]
    robust = bool(rs1 >= 0.85 and min(jk) >= 0.85)
    # append the topology comparison to calibration.md (calibrate_final.py rewrites that file first)
    cal = os.path.join(D, "calibration.md")
    marker = "\n\n## Topology term (pi anchors)"
    base = open(cal, encoding="utf-8").read().split(marker)[0]
    open(cal, "w", encoding="utf-8").write(base + marker + "\nSource: scripts/topology_h3.py -> data/topology_h3_report.md.\n"
        + "\n".join("- " + v for v in verdict)
        + f"\n- Gate (scaffold-LOSO >= 0.85): gap+ncp {rs0:.3f} {'PASS' if rs0 >= 0.85 else 'FAIL'}; "
          f"gap+ncp+topo {rs1:.3f} {'PASS' if rs1 >= 0.85 else 'FAIL'}. Class-LOSO: {rc0:.3f} -> {rc1:.3f}.\n"
          f"- Worst +topo score after removing one anchor: {min(jk):.3f} (without {names[int(np.argmin(jk))]}); robust: {'YES' if robust else 'NO'}.\n")

    # record coefficients
    fc["rescue_Emax_gap_ncp_topo"] = {
        "a": float(c1f[0]), "b": float(c1f[1]), "d_topo": float(c1f[2]),
        "intercept": float(c1f[3]), "t_topo": float(t1[2]),
        "in_r2": round(r2in1, 4), "loso_scaff_r2": round(rs1, 4),
        "loso_nm_r2": round(r2nm1, 4), "loso_class_r2": round(rc1, 4),
        "mae_nm": round(mae_nm1, 1), "gate": bool(rs1 >= 0.85),
        "jackknife_min_r2": round(float(min(jk)), 4), "robust": robust,
        "h3_para_minus_meta_nm": round(float(np.mean(d1)), 1),
    }
    json.dump(fc, open(os.path.join(D, "fit_coeffs.json"), "w"), indent=2)

    for line in lines:
        print(line)


if __name__ == "__main__":
    main()
