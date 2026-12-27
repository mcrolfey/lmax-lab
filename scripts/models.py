"""Phase 6: models vs baselines on the anchors, scaffold (Bemis-Murcko) split.

Models:
  HGB          HistGradientBoostingRegressor on all numeric descriptors
  QR           QuantileRegressor (median, alpha=0.01) + P10/P90 intervals
Baselines (OLS, each a single descriptor or descriptor group):
  B1_conj     lambda_max ~ n_conj_path          (conjugation length alone)
  B2_hammett  lambda_max ~ sum_sigma_p          (Hammett sum alone)
  B3_gap      lambda_max ~ gap_eV               (raw HOMO-LUMO gap alone)
Reference (not re-fitted): rescue calibration Emax = a*gap + b*ncp + c (data/fit_coeffs.json).

Split: leave-one-BM-scaffold-out (anchors sharing a scaffold fold together; never random).
Split hash: sha256 of sorted (anchor_id, scaffold) list -> reported in model_report.md.

Outputs: data/model_report.md, data/model_predictions.csv,
         figs/pred_vs_meas.png, figs/lmax_vs_conjlength.png
"""
import csv, hashlib, json, os, sys
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors
RDLogger.DisableLog("rdApp.*")
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.linear_model import LinearRegression
from sklearn.linear_model import QuantileRegressor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
AD = os.path.join(ROOT, "data", "anchor_descriptors.csv")
OUT_REPORT = os.path.join(ROOT, "data", "model_report.md")
OUT_PRED = os.path.join(ROOT, "data", "model_predictions.csv")

FEATURES = ["gap_eV", "n_conj_path", "BLA_A", "ct_dist_A", "donor_present",
            "sum_sigma_p_donor", "acceptor_present", "sum_sigma_p_acceptor",
            "n_backbone_tors", "backbone_dihedral_rmsd", "para_flag", "meta_flag", "ortho_flag"]
# dropped: solvent_pi_star (constant 0.60 for all anchors -> zero variance, no signal)


def load():
    rows = list(csv.DictReader(open(AD)))
    anchors = {r["anchor_id"]: r for r in csv.DictReader(open(os.path.join(ROOT, "data", "anchors.csv")))}
    for r in rows:
        r["class"] = anchors[r["anchor_id"]]["class"]
    y = np.array([float(r["lmax_nm"]) for r in rows])
    X = np.full((len(rows), len(FEATURES)), np.nan)
    for i, r in enumerate(rows):
        for j, f in enumerate(FEATURES):
            v = r[f]
            X[i, j] = float(v) if v != "" else np.nan
    # NaN policy (documented): column-median fill. NaNs occur for BLA (A18 malononitrile,
    # no single/double pair) and backbone_dihedral_rmsd (A01-A05 oligoacenes, A18: no backbone bond).
    colmed = np.nanmedian(X, axis=0)
    nanfilled = int(np.isnan(X).sum())
    Xn = np.where(np.isnan(X), colmed, X)
    return rows, y, Xn, X, nanfilled


from rdkit.Chem.Scaffolds import MurckoScaffold


def bm_scaffold(smi):
    m = MurckoScaffold.GetScaffoldForMol(Chem.MolFromSmiles(smi))
    return Chem.MolToSmiles(m)  # SMILES string, NOT Mol repr (Mol repr = memory addr -> unstable hash)


def r2(yt, yp):
    ss_res = np.sum((yt - yp) ** 2)
    ss_tot = np.sum((yt - yt.mean()) ** 2)
    return 1.0 - ss_res / ss_tot


def mae(yt, yp):
    return float(np.mean(np.abs(yt - yp)))


def pinball(yt, yp, q):
    return float(np.mean(np.maximum(q * (yt - yp), (q - 1) * (yt - yp))))


def loso(y, X, make_model, groups):
    """Leave-one-group-out. Returns (preds, R2, MAE). Groups = scaffold label per row."""
    preds = np.full(len(y), np.nan)
    for g in set(groups):
        tr = np.array([i for i in range(len(y)) if groups[i] != g])
        te = np.array([i for i in range(len(y)) if groups[i] == g])
        m = make_model()
        m.fit(X[tr], y[tr])
        preds[te] = m.predict(X[te])
    return preds, r2(y, preds), mae(y, preds)


def main():
    rows, y, X, Xraw, nanfilled = load()
    scaffolds = [bm_scaffold(r["smiles"]) for r in rows]
    n_unique = len(set(scaffolds))
    groups = scaffolds  # anchors sharing a scaffold fold together

    # split hash (requirement: report split + hash)
    h = hashlib.sha256("\n".join(sorted(f"{r['anchor_id']}|{s}" for r, s in zip(rows, scaffolds))).encode()).hexdigest()
    print(f"anchors={len(rows)} unique_scaffolds={n_unique} nan_filled={nanfilled} split_hash={h[:16]}...")

    results = {}
    pred_store = {}

    # --- HGB (full) ---
    def mk_hgb():
        return HistGradientBoostingRegressor(max_iter=200, max_depth=3, min_samples_leaf=3,
                                             learning_rate=0.1, random_state=42)
    p_in_hgb = mk_hgb().fit(X, y).predict(X)
    p_lo_hgb, r2_lo_hgb, mae_lo_hgb = loso(y, X, mk_hgb, groups)
    results["HGB"] = dict(in_r2=r2(y, p_in_hgb), in_mae=mae(y, p_in_hgb),
                          loso_r2=r2_lo_hgb, loso_mae=mae_lo_hgb)
    pred_store["HGB"] = p_in_hgb

    # --- Quantile regression (median + P10/P90) ---
    def qr(q, alpha=0.01):
        return QuantileRegressor(quantile=q, alpha=alpha, solver="highs")
    p_in_qr = qr(0.5).fit(X, y).predict(X)
    p_lo_qr, r2_lo_qr, mae_lo_qr = loso(y, X, lambda: qr(0.5), groups)
    p_in_q10 = qr(0.1).fit(X, y).predict(X)
    p_in_q90 = qr(0.9).fit(X, y).predict(X)
    cov_in = float(np.mean((y >= p_in_q10) & (y <= p_in_q90)))
    results["QR_median"] = dict(in_r2=r2(y, p_in_qr), in_mae=mae(y, p_in_qr),
                                loso_r2=r2_lo_qr, loso_mae=mae_lo_qr,
                                pinball_in=pinball(y, p_in_qr, 0.5),
                                pinball_loso=pinball(y, p_lo_qr, 0.5),
                                p10_p90_coverage_in=cov_in, alpha=0.01)
    pred_store["QR_median"] = p_in_qr

    # --- Baselines ---
    def fit_ols(xcol, y_):
        m = LinearRegression().fit(xcol.reshape(-1, 1), y_)
        return m
    for name, col in [("B1_conj", "n_conj_path"), ("B2_hammett", "sum_sigma_p_donor"),
                      ("B3_gap", "gap_eV")]:
        xcol = np.array([float(r[col]) for r in rows])
        m = fit_ols(xcol, y)
        p_in = m.predict(xcol.reshape(-1, 1))
        p_lo, r2_lo, mae_lo = loso(y, xcol.reshape(-1, 1), lambda: LinearRegression(), groups)
        results[name] = dict(in_r2=r2(y, p_in), in_mae=mae(y, p_in),
                             loso_r2=r2_lo, loso_mae=mae_lo,
                             a=float(m.coef_[0]), b=float(m.intercept_))
        pred_store[name] = p_in
    # B2 = hammett SUM (donor+acceptor sigma_p), per spec "Hammett sum alone"
    xsum = np.array([float(r["sum_sigma_p_donor"]) + float(r["sum_sigma_p_acceptor"]) for r in rows])
    m = fit_ols(xsum, y)
    p_in = m.predict(xsum.reshape(-1, 1))
    p_lo, r2_lo, mae_lo = loso(y, xsum.reshape(-1, 1), lambda: LinearRegression(), groups)
    results["B2_hammett"] = dict(in_r2=r2(y, p_in), in_mae=mae(y, p_in),
                                 loso_r2=r2_lo, loso_mae=mae_lo,
                                 a=float(m.coef_[0]), b=float(m.intercept_),
                                 note="B2 uses donor+acceptor sigma_p SUM (Hammett sum alone)")
    pred_store["B2_hammett"] = p_in

    # --- Rescue reference (from fit_coeffs.json, Emax space -> nm) ---
    fc = json.load(open(os.path.join(ROOT, "data", "fit_coeffs.json")))["rescue_Emax_gap_ncp"]
    a, b, c = fc["a"], fc["b"], fc["c"]
    gap_idx = FEATURES.index("gap_eV"); ncp_idx = FEATURES.index("n_conj_path")
    p_in_resc = 1239.84 / (a * X[:, gap_idx] + b * X[:, ncp_idx] + c)
    # rescue subset = pi anchors (exclude aminoazobenzene/malononitrile/arylidenemalononitrile)
    res_mask = np.array([r["class"] not in ("aminoazobenzene", "malononitrile",
                                            "arylidenemalononitrile") for r in rows])
    Esub_full = np.where(res_mask, 1239.84 / y, np.nan)  # length len(y), NaN outside subset
    preds_e = np.full(len(y), np.nan)
    garr = np.array(groups)
    for g in set(garr[res_mask]):
        tr = res_mask & (garr != g)
        te = res_mask & (garr == g)
        Xtr = np.column_stack([X[tr, gap_idx], X[tr, ncp_idx], np.ones(int(tr.sum()))])
        Xte = np.column_stack([X[te, gap_idx], X[te, ncp_idx], np.ones(int(te.sum()))])
        m2 = LinearRegression().fit(Xtr, Esub_full[tr])
        preds_e[te] = m2.predict(Xte)
    p_resc_lo_nm = 1239.84 / preds_e
    r2_res_lo_nm = r2(y[res_mask], p_resc_lo_nm[res_mask])
    mae_res_lo_nm = mae(y[res_mask], p_resc_lo_nm[res_mask])
    results["rescue_reference"] = dict(in_r2=r2(y, p_in_resc), in_mae=mae(y, p_in_resc),
                                       loso_r2=r2_res_lo_nm, loso_mae=mae_res_lo_nm,
                                       loso_r2_coeff=fc["loso_scaff_r2"],
                                       note="Emax=a*gap+b*ncp+c, pi anchors; loso_r2_coeff from calibration.md (Emax space); loso_r2/mae recomputed in nm space on the pi-anchor subset")
    pred_store["rescue_reference"] = p_in_resc

    # --- report ---
    hgb_r2, b3_r2, b1_r2, b2_r2, qr_r2, resc_r2 = (results["HGB"]["loso_r2"], results["B3_gap"]["loso_r2"],
                                                   results["B1_conj"]["loso_r2"], results["B2_hammett"]["loso_r2"],
                                                   results["QR_median"]["loso_r2"], results["rescue_reference"]["loso_r2"])
    if hgb_r2 < min(b1_r2, b2_r2, b3_r2):
        hgb_verdict = "WORSE than all baselines"
    elif hgb_r2 > max(b1_r2, b2_r2, b3_r2) + 0.02:
        hgb_verdict = "BETTER than all baselines"
    else:
        hgb_verdict = "~ comparable to baselines (not clearly better)"
    qr_verdict = "beats all baselines" if qr_r2 > max(b1_r2, b2_r2, b3_r2) else "does NOT beat all baselines"
    verdict = (f"full HGB LOSO R2={hgb_r2:.3f} -> {hgb_verdict}; "
               f"QR_median LOSO R2={qr_r2:.3f} {qr_verdict} "
               f"(B1={b1_r2:.3f}, B2={b2_r2:.3f}, B3={b3_r2:.3f}); "
               f"rescue reference LOSO R2={resc_r2:.3f} (pi-anchor subset, not directly comparable)")
    lines = [f"# Model report — lambda_max prediction from descriptors ({len(rows)} anchors)", "",
             "Target: lambda_max (nm). Split: leave-one-BM-scaffold-out (never random).",
             f"Split hash (sha256 of sorted anchor_id|scaffold): `{h}`",
             f"Unique BM scaffolds: {n_unique}/{len(rows)}; NaN column-median filled: {nanfilled} cells (backbone_dihedral_rmsd of the oligoacenes: no backbone bond).",
             f"Dropped feature: solvent_pi_star (constant 0.60, zero variance).", ""]
    lines.append("| model | in R2 | in MAE(nm) | LOSO R2 | LOSO MAE(nm) | notes |")
    lines.append("|---|---|---|---|---|---|")
    for name in ["HGB", "QR_median", "B1_conj", "B2_hammett", "B3_gap", "rescue_reference"]:
        r = results[name]
        note = r.get("note", "")
        extra = ""
        if name == "QR_median":
            extra = f"pinball_in={r['pinball_in']:.3f} pinball_loso={r['pinball_loso']:.3f} P10-P90 coverage={r['p10_p90_coverage_in']:.2f} alpha={r['alpha']}"
        if name in ("B1_conj", "B2_hammett", "B3_gap"):
            extra = f"a={r['a']:.4f} b={r['b']:.3f}"
        if extra:
            note = (note + "; " + extra) if note else extra
        lines.append(f"| {name} | {r['in_r2']:.3f} | {r['in_mae']:.1f} | {r['loso_r2']:.3f} | "
                     f"{r['loso_mae']:.1f} | {note} |")
    lines += ["", "## Verdict",
              f"- Full HGB model: LOSO scaffold R2 = {hgb_r2:.3f} -> **{hgb_verdict}**. "
              f"In-sample R2 = {results['HGB']['in_r2']:.3f} (MAE {results['HGB']['in_mae']:.1f} nm) is overfit: "
              f"{len(rows)} anchors / {X.shape[1]} descriptors cannot support 200 boosting iterations.",
              f"- Quantile regression (median, alpha=0.01): LOSO R2 = {qr_r2:.3f}, MAE {results['QR_median']['loso_mae']:.1f} nm "
              f"-> {qr_verdict}; P10-P90 interval coverage {results['QR_median']['p10_p90_coverage_in']:.2f}.",
              f"- Baselines: conjugation-alone (B1) R2={b1_r2:.3f} ({results['B1_conj']['a']:.2f} nm per atom); "
              f"Hammett-sum-alone (B2) R2={b2_r2:.3f}; gap-alone (B3) R2={b3_r2:.3f}.",
              f"- Rescue reference (pi anchors, Emax=a*gap+b*ncp+c): LOSO R2 = {resc_r2:.3f} (nm), "
              f"{fc['loso_scaff_r2']:.3f} (Emax) -> gate >= 0.85 {('PASS' if fc['robust'] else 'PASS but NOT ROBUST') if fc['gate'] else 'FAIL'} (calibration.md).",
              f"- Plain statement: full HGB is {hgb_verdict}; quantile regression {qr_verdict}.",
              "- HGB/QR are fit on ALL anchors incl. the azo (n-orbital) class; the rescue subset excludes it, "
              "so its LOSO R2 is not directly comparable.", ""]
    open(OUT_REPORT, "w", encoding="utf-8").write("\n".join(lines))
    print(verdict)

    # --- predictions csv ---
    with open(OUT_PRED, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["anchor_id", "name", "class", "scaffold", "lmax_meas_nm"] +
                   ["pred_" + m for m in pred_store] +
                   ["resid_HGB_nm", "resid_rescue_nm"])
        for i, r in enumerate(rows):
            w.writerow([r["anchor_id"], r["name"], r["class"], scaffolds[i], r["lmax_nm"]] +
                       [round(float(pred_store[m][i]), 1) for m in pred_store] +
                       [round(y[i] - pred_store["HGB"][i], 1),
                        round(y[i] - pred_store["rescue_reference"][i], 1)])

    # --- figs ---
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    models = ["rescue_reference", "HGB", "QR_median", "B1_conj", "B2_hammett", "B3_gap"]
    titles = {"rescue_reference": "Rescue calib (Emax=a·gap+b·ncp+c, pi anchors)",
              "HGB": "HGB (all anchors, all descriptors)",
              "QR_median": "Quantile regression median (all)",
              "B1_conj": "Baseline: conjugation length alone",
              "B2_hammett": "Baseline: Hammett sum alone",
              "B3_gap": "Baseline: raw HOMO-LUMO gap alone"}
    fig, axes = plt.subplots(2, 3, figsize=(15, 9))
    for ax, m in zip(axes.ravel(), models):
        p = pred_store[m]
        ax.scatter(y, p, c="#1f77b4", s=40)
        lims = [min(y.min(), p.min()) - 20, max(y.max(), p.max()) + 20]
        ax.plot(lims, lims, "k--", lw=1)
        ax.set_xlim(lims); ax.set_ylim(lims)
        ax.set_xlabel("measured lambda_max (nm)"); ax.set_ylabel("predicted (nm)")
        ax.set_title(titles[m] + f"\nin R2={results[m]['in_r2']:.3f}  LOSO R2={results[m]['loso_r2']:.3f}", fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(ROOT, "figs", "pred_vs_meas.png"), dpi=130)
    print("wrote figs/pred_vs_meas.png")

    # lmax vs conj length
    ncp = X[:, FEATURES.index("n_conj_path")]
    m = fit_ols(ncp, y)
    xs = np.linspace(ncp.min(), ncp.max(), 50)
    classes = [r["class"] for r in rows]
    cmap = plt.cm.tab10
    uniq = sorted(set(classes))
    fig, ax = plt.subplots(figsize=(7, 5))
    for k, c in enumerate(uniq):
        idx = [i for i, cc in enumerate(classes) if cc == c]
        ax.scatter(ncp[idx], y[idx], label=c, s=40, color=cmap(k % 10))
    ax.plot(xs, m.predict(xs.reshape(-1, 1)), "k-", lw=1.5,
            label=f"OLS a={m.coef_[0]:.2f} nm/atom, R2={results['B1_conj']['in_r2']:.3f}")
    ax.set_xlabel("n_conj_path (atoms in largest conjugated component)")
    ax.set_ylabel("lambda_max (nm)")
    ax.set_title("lambda_max vs conjugation length (all anchors, OLS)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(ROOT, "figs", "lmax_vs_conjlength.png"), dpi=130)
    print("wrote figs/lmax_vs_conjlength.png")
    print("wrote", OUT_REPORT, "and", OUT_PRED)


if __name__ == "__main__":
    main()
