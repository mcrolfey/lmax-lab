"""Phase 8: data/bench_handoff.md (top-5, exact recipe + 4 controls + falsifier)
and data/measurements_template.csv (fixed columns, measured_* blank).

Recipe (UV-Vis, EtOH — matches anchor solvent class):
  1.0 mM stock (MW/100 mg in 10 mL EtOH), diluted 1:100 to 10 uM; quartz cuvette 1 cm; scan 200-800 nm;
  solvent blank; 3 independent replicates; report lambda_max at the ICT/p-band maximum.
Controls (4):
  C1 donor-free acceptor analog (donor=H, same core/acceptor/linker/pattern) -> isolates donor effect (H2).
  C2 known standard with cited lmax (4-nitroaniline, 375 nm EtOH; anchor A10) -> instrument calibration.
  C3 solvent blank (EtOH) -> baseline.
  C4 repeat of the same sample -> reproducibility (target sigma <= 2 nm).
Falsifier: model falsified if measured lmax < predicted - 2 x model MAE
  OR the D+A red-shift vs C1 (donor-free) is <= 0 nm (no donor-induced red shift).
"""
import csv, json, os
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors
RDLogger.DisableLog("rdApp.*")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CAND = os.path.join(ROOT, "data", "candidates.csv")
LIB = os.path.join(ROOT, "data", "library.csv")
OUT_MD = os.path.join(ROOT, "data", "bench_handoff.md")
OUT_CSV = os.path.join(ROOT, "data", "measurements_template.csv")

MODEL = json.load(open(os.path.join(ROOT, "data", "fit_coeffs.json")))["rescue_Emax_gap_ncp_topo"]
MAE_NM = MODEL["mae_nm"]
FALSIFIER_NM = 2 * MAE_NM
STOCK_MM = 1.0       # stock concentration, mM
FLASK_ML = 10.0      # volumetric flask, mL
DILUTION = 100       # stock -> working solution (strong pi-pi* bands saturate at 1 mM / 1 cm)
WORKING_MM = STOCK_MM / DILUTION  # 0.01 mM = 10 uM
PARA_PATTERNS = ("para", "alpha,alpha", "para-like")

TEMPLATE_COLS = ["id", "canonical_smiles", "core", "donor", "acceptor", "linker", "pattern",
                 "pred_lmax_nm", "pred_emax_eV", "in_domain", "sa_score", "air_sensitive",
                 "low_solubility", "measured_lmax_nm", "measured_emax_eV", "measured_blank_nm",
                 "solvent", "method", "concentration_mm", "path_length_cm", "temperature_K",
                 "n_repeats", "operator", "date", "notes", "provenance"]


def stock_mass_mg(mw):
    """mg of compound for FLASK_ML of STOCK_MM stock: mmol/L * mL / 1000 = mmol; * g/mol = mg."""
    return STOCK_MM * FLASK_ML / 1000 * mw


def find_control(donor, acceptor, core, pattern, linker, smi_lib):
    """Donor-free (donor=H) analog of the same core/acceptor/linker/pattern."""
    best = None
    for r in smi_lib:
        if (r["core"] == core and r["acceptor"] == acceptor and r["linker"] == linker
                and r["pattern"] == pattern and r["donor"] == "H"):
            return r
    return best


def main():
    rows = list(csv.DictReader(open(CAND)))
    lib = {r["id"]: r for r in csv.DictReader(open(LIB))}
    gaps = {r["id"]: r for r in csv.DictReader(open(os.path.join(ROOT, "data", "gap.csv")))}
    fc = MODEL
    indom = [r for r in rows if r["in_domain"] == "1"]
    indom.sort(key=lambda r: -float(r["pred_lmax_nm"]))
    top5 = indom[:5]

    by_scaffold = {}
    for r in top5:
        by_scaffold.setdefault(r["scaffold"], []).append(r["id"])
    shared = ["/".join(ids) for ids in by_scaffold.values() if len(ids) > 1]
    dup_note = (f"top-5 span {len(by_scaffold)} scaffolds"
                + (f" ({', '.join(shared)} share a scaffold)" if shared else ""))

    def ctrl_pred(lid, pattern):
        g = gaps.get(lid, {})
        gp = float(g.get("gap_eV", "nan")) if g.get("gap_eV") else float("nan")
        ncp = int(lib[lid]["n_conj_path"])
        topo = 1.0 if pattern in PARA_PATTERNS else 0.0
        emax = fc["a"] * gp + fc["b"] * ncp + fc["d_topo"] * topo + fc["intercept"]
        return 1239.84 / emax

    lines = ["# Bench handoff — top 5 candidates", "",
             ("" if fc["robust"] else f"> **NOT READY FOR THE BENCH.** The ranking model does not pass validation robustly (scaffold-LOSO R2 = {fc['loso_scaff_r2']:.3f}, worst {fc['jackknife_min_r2']:.3f} with one anchor removed, "
              f"needs 0.85; MAE {fc['mae_nm']:.1f} nm). Do not synthesise or order anything from this list.\n"),
             f"Ranking model: rescue + topology Emax = "
             f"{fc['a']:.4f}*gap + {fc['b']:.4f}*ncp + {fc['d_topo']:.4f}*topo + {fc['intercept']:.4f} "
             f"(data/fit_coeffs.json; t_topo={fc['t_topo']:.2f} NOT significant, class-LOSO R2 {fc['loso_class_r2']:.3f}; "
             f"data/topology_h3_report.md).",
             f"Falsifier threshold: 2 x rescue+topo MAE = {FALSIFIER_NM:.0f} nm.",
             f"NOTE: {dup_note}; diversity is covered by the Butina-25 subset (data/candidates.csv).", ""]
    for k, r in enumerate(top5, 1):
        smi = r["canonical_smiles"]
        mol = Chem.MolFromSmiles(smi)
        mw = Descriptors.MolWt(mol); logp = Crippen.MolLogP(mol)
        ctrl = find_control(r["donor"], r["acceptor"], r["core"], r["pattern"], r["linker"], lib.values())
        ctrl_smi = ctrl["canonical_smiles"] if ctrl else "n/a"
        ctrl_lmax = f"{ctrl_pred(ctrl['id'], r['pattern']):.0f} nm" if ctrl else "n/a"
        lines += [f"## {k}. {r['id']} — {r['core']}/{r['pattern']} donor={r['donor']} acceptor={r['acceptor']} linker={r['linker']}",
                  f"- SMILES: `{smi}`",
                  f"- MW = {mw:.1f} g/mol; Crippen logP = {logp:.2f}; SA_Score = {r['sa_score']}; air_sensitive = {r['air_sensitive']}; low_solubility = {r['low_solubility']}",
                  f"- n_conj_path = {r['n_conj_path']}; gap = {r['gap_eV']} eV; BLA = {r['BLA_A']} A; ct_dist = {r['ct_dist_A']} A",
                  f"- PREDICTED lambda_max = {r['pred_lmax_nm']} nm (Emax = {r['pred_emax_eV']} eV); in_domain = {r['in_domain']}",
                  f"- H2 flag (core,pattern monotonic): {r['h2_ok_core_pattern']}",
                  "",
                  "**Exact recipe (UV-Vis, EtOH):**",
                  f"  1. Weigh MW/100 mg = {stock_mass_mg(mw):.2f} mg of the compound into a {FLASK_ML:.0f} mL volumetric flask.",
                  "  2. Dissolve in absolute EtOH (Kamlet-Taft pi* = 0.60, matches anchor class) and make up to 10.0 mL -> 1.0 mM stock. "
                  f"Dilute {FLASK_ML * 1000 / DILUTION:.0f} uL of stock to {FLASK_ML:.1f} mL with EtOH -> {WORKING_MM * 1000:.0f} uM working solution; "
                  "adjust the dilution if peak absorbance is outside 0.1-1.0.",
                  "  3. Quartz cuvette, 1.0 cm path. Scan 200-800 nm, 1 nm step, 1 nm slit.",
                  "  4. Blank with pure EtOH (C3). Reference = air.",
                  "  5. Report lambda_max at the ICT/p-band maximum; 3 independent replicates (C4), target sigma <= 2 nm.",
                  "  6. If air_sensitive = 1 (aniline/dialkylaniline), prepare under N2 and measure within 30 min (air oxidation).",
                  "",
                  "**Controls (4):**",
                  f"  C1 donor-free acceptor analog (donor=H): `{ctrl_smi}` (pred lmax = {ctrl_lmax} nm) -> isolates the donor red-shift (H2).",
                  "  C2 known standard: 4-nitroaniline, lambda_max = 375 nm (EtOH; anchor A10) -> instrument calibration.",
                  "  C3 solvent blank: absolute EtOH -> baseline / stray-absorbance check.",
                  "  C4 same-sample repeat (3x) -> reproducibility (sigma <= 2 nm).",
                  "",
                  f"**Falsifier:** model falsified for this molecule if measured lmax < {float(r['pred_lmax_nm']) - FALSIFIER_NM:.0f} nm "
                  f"(pred - {FALSIFIER_NM:.0f} nm) OR the D+A red-shift vs C1 (donor-free) <= 0 nm.",
                  "  F1 (pred margin) is the primary falsifier; F2 (D+A shift) is secondary -- dry-run "
                  "(data/falsifier_dryrun_report.md) shows F2 false-fires on donor==H references and on "
                  "diazine/para-like where the model inverts the donor red-shift.",
                  ""]
    open(OUT_MD, "w", encoding="utf-8").write("\n".join(lines))

    # measurements template: top5 + all in-domain (measured_* blank)
    with open(OUT_CSV, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=TEMPLATE_COLS)
        w.writeheader()
        for r in indom:
            w.writerow({
                "id": r["id"], "canonical_smiles": r["canonical_smiles"], "core": r["core"],
                "donor": r["donor"], "acceptor": r["acceptor"], "linker": r["linker"],
                "pattern": r["pattern"], "pred_lmax_nm": r["pred_lmax_nm"], "pred_emax_eV": r["pred_emax_eV"],
                "in_domain": r["in_domain"], "sa_score": r["sa_score"], "air_sensitive": r["air_sensitive"],
                "low_solubility": r["low_solubility"],
                "measured_lmax_nm": "", "measured_emax_eV": "", "measured_blank_nm": "",
                "solvent": "EtOH", "method": "UV-Vis", "concentration_mm": f"{WORKING_MM:g}",
                "path_length_cm": "1.0", "temperature_K": "298", "n_repeats": "3",
                "operator": "", "date": "", "notes": "",
                "provenance": "pred=rescue_calib(computed); measured_* = to_fill(bench); flags=assumed(thresholds)",
            })
    print(f"bench_handoff.md: top-5 written; measurements_template.csv: {len(indom)} in-domain rows (measured_* blank)")


if __name__ == "__main__":
    main()
