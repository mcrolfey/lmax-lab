"""Phase 7: data/candidates.csv + data/precursors.csv + data/candidates_summary.md.

Ranking model (operative, PROMOTED 2026-12-21): rescue calibration + topology term
Emax = a*gap + b*ncp + d_topo*topo + intercept (data/fit_coeffs.json, key rescue_Emax_gap_ncp_topo),
lmax_pred = 1239.84 / Emax_pred.
topo = 1.0 if pattern in ("para", "alpha,alpha", "para-like") else 0.0 (through-conjugation possible;
matches h3_check.py / topology_h3.py library rule). Caveats (documented in data/topology_h3_report.md):
with corrected anchor structures (2026-12-27) no model passes the scaffold-LOSO gate and the topology
term makes validation worse, so this ranking is illustrative only.
In-domain = NOT(linker==azo) AND NOT(acceptor==malononitrile) (those classes were excluded from the
rescue calibration -> extrapolation, flagged).

Flags (assumed thresholds, documented):
  sa_score        rdkite Contrib/SA_Score sascorer.calculateScore (synthetic-accessibility score, 1=best)
  air_sensitive  1 if donor in {NH2,NMe2,NEt2,PhNH} (aniline/dialkylaniline air-oxidation)
  low_solubility 1 if Crippen logP > 4.5 OR MW > 350 (thresholds assumed, documented)

H2 monotonicity: per (core, pattern), mean pred lmax of donor+acceptor vs donor-only vs
acceptor-only (in-domain only). Flag = monotonic (D+A > both singles).

Top-25: highest pred lmax among in-domain. Butina-25: ECFP4 (r=2, 1024 bit) Butina cluster
(cutoff 0.6), one representative per cluster, sorted by pred lmax; fill to 25 if <25 clusters.
"""
import csv, os, sys
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.Contrib.SA_Score import sascorer
from rdkit.ML.Cluster import Butina
RDLogger.DisableLog("rdApp.*")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LIB = os.path.join(ROOT, "data", "library.csv")
DESC = os.path.join(ROOT, "data", "descriptors.csv")
FC = os.path.join(ROOT, "data", "fit_coeffs.json")
OUT = os.path.join(ROOT, "data", "candidates.csv")
OUT_PREC = os.path.join(ROOT, "data", "precursors.csv")
OUT_SUM = os.path.join(ROOT, "data", "candidates_summary.md")

AIR_SENSITIVE_DONORS = {"NH2", "NMe2", "NEt2", "PhNH"}
OUT_OF_DOMAIN_LINKERS = {"azo"}
OUT_OF_DOMAIN_ACCEPTORS = {"malononitrile"}
PARA_PATTERNS = ("para", "alpha,alpha", "para-like")  # through-conjugation -> topo=1


def rescue_pred(gap, ncp, topo, fc):
    emax = fc["a"] * gap + fc["b"] * ncp + fc["d_topo"] * topo + fc["intercept"]
    return 1239.84 / emax, emax


def json_fc():
    import json
    return json.load(open(FC))["rescue_Emax_gap_ncp_topo"]


def bm_scaffold(smi):
    return Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(Chem.MolFromSmiles(smi)))


def main():
    lib = list(csv.DictReader(open(LIB)))
    desc = {r["id"]: r for r in csv.DictReader(open(DESC))}
    fc = json_fc()

    rows = []
    for r in lib:
        lid = r["id"]
        d = desc.get(lid, {})
        gap = float(d["gap_eV"]) if d.get("gap_eV") else float("nan")
        ncp = int(r["n_conj_path"])
        topo = 1.0 if r["pattern"] in PARA_PATTERNS else 0.0
        pred_nm, pred_ev = rescue_pred(gap, ncp, topo, fc)
        in_domain = 0 if (r["linker"] in OUT_OF_DOMAIN_LINKERS or r["acceptor"] in OUT_OF_DOMAIN_ACCEPTORS) else 1
        mol = Chem.MolFromSmiles(r["canonical_smiles"])
        sa = sascorer.calculateScore(mol)
        logp = Crippen.MolLogP(mol)
        mw = Descriptors.MolWt(mol)
        air = 1 if r["donor"] in AIR_SENSITIVE_DONORS else 0
        low_sol = 1 if (logp > 4.5 or mw > 350) else 0
        rows.append({
            "id": lid, "canonical_smiles": r["canonical_smiles"], "core": r["core"],
            "donor": r["donor"], "acceptor": r["acceptor"], "linker": r["linker"],
            "pattern": r["pattern"], "n_conj_path": ncp, "gap_eV": round(gap, 4),
            "topo": int(topo), "ct_dist_A": d.get("ct_dist_A", ""), "BLA_A": d.get("BLA_A", ""),
            "pred_lmax_nm": round(pred_nm, 1), "pred_emax_eV": round(pred_ev, 4),
            "in_domain": in_domain, "sa_score": round(sa, 2),
            "air_sensitive": air, "low_solubility": low_sol,
            "scaffold": bm_scaffold(r["canonical_smiles"]),
        })

    # --- H2 monotonicity (in-domain only) ---
    # LIBRARY LIMITATION: acceptor set has no "H" (all 6 are real acceptors), so a true
    # donor-only (acceptor-free) molecule does not exist. H2 tested as:
    #   mean(D+A) > mean(A-only = donor==H)  [adding a donor red-shifts]
    #   and mean(D+A) > mean(D-only = acceptor==H) IF that group exists (it does not -> NaN, documented).
    h2 = {}
    for core in sorted(set(r["core"] for r in rows)):
        for pattern in sorted(set(r["pattern"] for r in rows)):
            grp = [r for r in rows if r["core"] == core and r["pattern"] == pattern and r["in_domain"]]
            if not grp:
                continue
            da = [r["pred_lmax_nm"] for r in grp if r["donor"] != "H" and r["acceptor"] != "H"]
            don = [r["pred_lmax_nm"] for r in grp if r["donor"] != "H" and r["acceptor"] == "H"]
            acc = [r["pred_lmax_nm"] for r in grp if r["donor"] == "H" and r["acceptor"] != "H"]
            ref = [r["pred_lmax_nm"] for r in grp if r["donor"] == "H" and r["acceptor"] == "H"]
            if not da or not acc:
                continue
            m_da = float(np.mean(da))
            m_don = float(np.mean(don)) if don else float("nan")
            m_acc = float(np.mean(acc))
            m_ref = float(np.mean(ref)) if ref else float("nan")
            mono = (m_da > m_acc) and (m_don != m_don or m_da > m_don)
            h2[(core, pattern)] = dict(n_da=len(da), n_don=len(don), n_acc=len(acc),
                                       m_da=m_da, m_don=m_don, m_acc=m_acc, m_ref=m_ref, mono=mono)
    for r in rows:
        key = (r["core"], r["pattern"])
        r["h2_ok_core_pattern"] = int(h2.get(key, {}).get("mono", 0)) if key in h2 else ""

    # --- Top-25 (in-domain, by pred lmax) ---
    indom = [r for r in rows if r["in_domain"]]
    top25 = sorted(indom, key=lambda r: -r["pred_lmax_nm"])[:25]
    top25_ids = {r["id"] for r in top25}
    top25_scaff = len({r["scaffold"] for r in top25})

    # --- Butina-25 (ECFP4 r=2, 1024 bit; Tanimoto SIMILARITY cutoff 0.6 = distance 0.4) ---
    # rdkit 2026.9.3: rdkit.ML.Cluster.Butina exposes only ClusterData (classic ButinaCluster/
    # ClusterFingerprints removed) -> build Tanimoto distance matrix, ClusterData(isDistData=True).
    from rdkit.DataStructs import TanimotoSimilarity
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)
    fps = [gen.GetFingerprint(Chem.MolFromSmiles(r["canonical_smiles"])) for r in indom]
    n = len(fps)
    dmat = np.zeros((n, n))
    for i in range(n):
        for j in range(i):
            dmat[i, j] = dmat[j, i] = 1.0 - TanimotoSimilarity(fps[i], fps[j])
    clust = Butina.ClusterData(dmat, n, 0.4, isDistData=True)
    reps = []
    for c in clust:
        best = max((indom[i] for i in c), key=lambda r: r["pred_lmax_nm"])
        reps.append(best)
    reps.sort(key=lambda r: -r["pred_lmax_nm"])
    if len(reps) < 25:  # fill with next-highest not already picked
        picked = {r["id"] for r in reps}
        for r in sorted(indom, key=lambda r: -r["pred_lmax_nm"]):
            if r["id"] not in picked:
                reps.append(r); picked.add(r["id"])
            if len(reps) == 25:
                break
    butina_ids = {r["id"] for r in reps[:25]}
    butina_scaff = len({r["scaffold"] for r in reps[:25]})

    for r in rows:
        r["in_top25"] = int(r["id"] in top25_ids)
        r["in_butina25"] = int(r["id"] in butina_ids)
        r["provenance"] = ("pred=rescue_calib+topo(computed,fit_coeffs.json rescue_Emax_gap_ncp_topo; "
                           "topo=computed(pattern)); sa_score=computed(rdkit SAScore); "
                           "air/low_sol=assumed(thresholds); in_domain=computed(library linker/acceptor); "
                           "scaffold=computed(Bemis-Murcko); h2_flag=computed(library means)")

    fieldnames = ["id", "canonical_smiles", "core", "donor", "acceptor", "linker", "pattern",
                  "n_conj_path", "gap_eV", "topo", "ct_dist_A", "BLA_A", "pred_lmax_nm", "pred_emax_eV",
                  "in_domain", "sa_score", "air_sensitive", "low_solubility", "scaffold",
                  "h2_ok_core_pattern", "in_top25", "in_butina25", "provenance"]
    with open(OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames); w.writeheader(); w.writerows(rows)

    # --- precursors (~150) ---
    cores = {"benzene": "c1ccccc1", "biphenyl": "c1ccc(-c2ccccc2)cc1", "thiophene": "c1ccsc1",
             "phenylene_vinylene": "c1ccc(C=Cc2ccccc2)cc1", "phenylene_ethynylene": "c1ccc(C#Cc2ccccc2)cc1",
             "diazine": "c1cncnc1"}  # pyrimidine, as in enumerate_library.CORES
    core_variants = [("parent", ""), ("4-bromo", "Br"), ("4-iodo", "I"), ("4-boronate(pinacol)", "B(O)OC(C)(C)C(C)(C)O"),
                     ("4-formyl", "C=O")]
    donors = {"H": "", "MeO": "OC", "NH2": "N", "NMe2": "N(C)C", "NEt2": "N(CC)CC", "PhNH": "Nc1ccccc1"}
    donor_variants = [("parent", ""), ("N-Boc protected", "NC(=O)OC(C)(C)C"), ("arylboronate(pinacol)", "B(O)OC(C)(C)C(C)(C)O"),
                      ("HCl salt", ""), ("para-Br precursor", "Br")]
    acceptors = {"NO2": "[N+](=O)[O-]", "CN": "C#N", "CHO": "C=O", "COOMe": "C(=O)OC",
                 "malononitrile": "C=C(C#N)C#N", "CF3": "C(F)(F)F"}
    acc_variants = [("parent", ""), ("reduced(CH2OH/CH=N)", ""), ("acid(COOH)", "C(=O)O"),
                    ("ester/ amide", ""), ("boronate(pinacol)", "B(O)OC(C)(C)C(C)(C)O")]
    linkers = {"vinylene": "C=C", "ethynylene": "C#C", "azo": "N=N", "direct": ""}
    link_variants = [("parent", ""), ("vinyl/ethynyl boronate", ""), ("diazonium salt", "[N+]#N"),
                     ("Heck aldehyde", "C=O"), ("Sonogashira partner", "")]
    reagents = [("Pd(PPh3)4", "Pd"), ("Pd(dppf)Cl2", "Pd"), ("Pd(OAc)2", "Pd"), ("CuI", "Cu"),
                ("K2CO3", ""), ("NaOMe", ""), ("Et3N", ""), ("NBS", ""), ("NaNO2/HCl", ""),
                ("NaBH4", ""), ("PCC", ""), ("H2/Pd-C", ""), ("TFA (Boc removal)", ""), ("DMAP", ""),
                ("MgSO4", ""), ("molecular sieves 4A", "")]
    aux = [("EtOH", ""), ("MeCN", ""), ("THF", ""), ("toluene", ""), ("CH2Cl2", ""), ("DMF", ""),
           ("DMSO", ""), ("Et2O", ""), ("hexane", ""), ("EtOAc", ""), ("N2/Ar blanket", ""),
           ("silica gel 60", ""), ("TLC plates", ""), ("UV cuvette", ""), ("microspin column", ""),
           ("filter paper", ""), ("NMR tube", ""), ("HPLC vial", ""), ("centrifuge tube", ""), ("pipettes", "")]

    prec = []
    def add(role, name, smi, note):
        prec.append({"role": role, "name": name, "smiles": smi,
                     "commercial_note": note, "provenance": "smiles=computed(RDKit parse); availability=assumed(Sigma/TCI catalogue)"})
    for cn, cs in cores.items():
        for vn, sub in core_variants:
            smi = (cs + sub) if sub and cn != "diazine" else cs
            add("core", f"{cn}-{vn}", smi, "aromatic building block; halo/boronate for cross-coupling")
    for dn, ds in donors.items():
        for vn, sub in donor_variants:
            smi = ds if sub else ("c1ccccc1" if dn == "H" else ds)
            add("donor", f"{dn}-{vn}", smi, "pi-donor; Boc/salt for stability, Bpin for Suzuki")
    for an, as_ in acceptors.items():
        for vn, sub in acc_variants:
            smi = as_ if sub else ("c1ccccc1" if an == "H" else as_)
            add("acceptor", f"{an}-{vn}", smi, "pi-acceptor; redox/acid variants for tuning")
    for ln, ls in linkers.items():
        for vn, sub in link_variants:
            smi = ls if sub else ("c1ccccc1" if ln == "direct" else ls)
            add("linker", f"{ln}-{vn}", smi, "pi-bridge; boronate/alkyne/diazonium for coupling")
    for rn, _ in reagents:
        add("reagent", rn, "", "catalyst/base/oxidant; commercial")
    for an, _ in aux:
        add("auxiliary", an, "", "solvent/medium/consumable; commercial")

    with open(OUT_PREC, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["role", "name", "smiles", "commercial_note", "provenance"])
        w.writeheader(); w.writerows(prec)

    # --- summary ---
    n_mono = sum(1 for v in h2.values() if v["mono"])
    n_h2 = len(h2)
    lines = ["# Candidates summary", "",
             f"Library: {len(rows)} molecules; in-domain (excl. azo-linker + malononitrile acceptor): {len(indom)}.",
             ("" if fc["gate"] else f"**WARNING: the ranking model FAILS its validation gate (scaffold-LOSO R2 = {fc['loso_scaff_r2']:.3f}, needs 0.85). This ranking is illustrative only.**\n\n") +
             f"Ranking model: rescue + topology Emax = {fc['a']:.4f}*gap + {fc['b']:.4f}*ncp + {fc['d_topo']:.4f}*topo + {fc['intercept']:.4f} (data/fit_coeffs.json; t_topo={fc['t_topo']:.2f}, scaffold-LOSO R2 {fc['loso_scaff_r2']:.3f}, class-LOSO R2 {fc['loso_class_r2']:.3f}, MAE {fc['mae_nm']:.1f} nm; data/topology_h3_report.md).",
             f"Top-25 (in-domain, pred lmax): scaffolds represented = {top25_scaff} (gate >=8: {'PASS' if top25_scaff >= 8 else 'FAIL'}).",
             f"Butina-25 (ECFP4 r=2 1024-bit, Tanimoto SIMILARITY cutoff 0.6 = distance 0.4; rdkit ClusterData): clusters = {len(clust)}; representatives used = {len(reps[:25])}; scaffolds = {butina_scaff}.",
             "",
             "## H2 monotonicity (donor+acceptor together red-shift vs either alone; in-domain)",
             "NOTE: library acceptor set has no H -> true donor-only (acceptor-free) molecules do not exist;",
             "H2 = mean(D+A) > mean(A-only, donor==H); D-only reference = n/a (documented limitation).",
             "| core | pattern | n(D+A) | mean lmax(D+A) | mean lmax(D-only) | mean lmax(A-only) | mean lmax(ref) | monotonic |",
             "|---|---|---|---|---|---|---|---|"]
    for (core, pattern), v in sorted(h2.items()):
        mref = f"{v['m_ref']:.0f}" if v["m_ref"] == v["m_ref"] else "n/a"
        lines.append(f"| {core} | {pattern} | {v['n_da']} | {v['m_da']:.0f} | {v['m_don']:.0f} | {v['m_acc']:.0f} | {mref} | {'YES' if v['mono'] else 'no'} |")
    lines += ["", f"H2 monotonic in {n_mono}/{n_h2} (core, pattern) groups.",
              f"Flag column `h2_ok_core_pattern` in candidates.csv = 1 for molecules whose (core,pattern) group is monotonic.",
              "",
              "## Flags (assumed thresholds, documented)",
              f"- air_sensitive: donor in {{NH2,NMe2,NEt2,PhNH}} -> {sum(r['air_sensitive'] for r in rows)} molecules flagged.",
              f"- low_solubility: Crippen logP>4.5 OR MW>350 -> {sum(r['low_solubility'] for r in rows)} molecules flagged.",
              f"- sa_score: rdkit Contrib SAScore (1=best, 10=worst); range in library: "
              f"{min(r['sa_score'] for r in rows):.2f}-{max(r['sa_score'] for r in rows):.2f}.",
              "",
              f"## Precursors: {len(prec)} rows in data/precursors.csv (roles: core/donor/acceptor/linker/reagent/auxiliary; ~150 target)."]
    open(OUT_SUM, "w", encoding="utf-8").write("\n".join(lines))
    print(f"candidates.csv: {len(rows)} rows; in-domain {len(indom)}; top25 scaffolds {top25_scaff}; "
          f"butina clusters {len(clust)} reps {len(reps[:25])} scaffolds {butina_scaff}")
    print(f"H2 monotonic {n_mono}/{n_h2} groups; precursors {len(prec)}")
    print("wrote", OUT, OUT_PREC, OUT_SUM)


if __name__ == "__main__":
    main()
