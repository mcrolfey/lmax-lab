"""Compute the FULL descriptor set for the 21 anchors (consistent with library descriptors).
Reruns xtb --gfn2 --opt --molden per anchor, then BLA/CT/rmsd/n_conj from geometry.
Donor/acceptor/flags: hardcoded assignment table (documented below).
Writes data/anchor_descriptors.csv
"""
import csv, os, subprocess, sys
import numpy as np
from rdkit import Chem, RDLogger
from enumerate_library import conj_path_size
import xtb_gaps as X
import xtb_molden as XM
import descriptors as D
RDLogger.DisableLog("rdApp.*")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "data", "anchor_descriptors.csv")
WORK = os.path.join(ROOT, "data", "work_anchor")

# anchor_id -> (donor, [acceptors], pattern)
ASSIGN = {
    "A01": ("H", [], "none"),            # benzene
    "A02": ("H", [], "none"),            # naphthalene
    "A03": ("H", [], "none"),            # anthracene
    "A04": ("H", [], "none"),            # tetracene
    "A05": ("H", [], "none"),            # pentacene
    "A06": ("H", [], "none"),            # bithiophene
    "A07": ("H", [], "none"),            # terthiophene
    "A08": ("H", [], "none"),            # quaterthiophene
    "A09": ("H", [], "none"),            # sexithiophene
    "A10": ("NH2", ["NO2"], "para"),     # 4-nitroaniline
    "A11": ("NH2", ["NO2"], "meta"),     # 3-nitroaniline
    "A12": ("OMe", ["NO2"], "para"),     # 4-nitrophenol (OH ~ OMe donor)
    "A13": ("NMe2", ["NO2"], "para"),    # N,N-dimethyl-4-nitroaniline
    "A14": ("H", [], "none"),            # azobenzene
    "A15": ("NH2", [], "para-like"),     # 4-aminoazobenzene
    "A16": ("NMe2", [], "para-like"),    # butter yellow
    "A17": ("NMe2", ["COOMe"], "para-like"),  # methyl red
    "A18": ("H", ["malononitrile"], "none"),  # malononitrile
    "A19": ("H", ["malononitrile"], "none"),  # benzylidenemalononitrile
    "A20": ("H", ["malononitrile", "NO2"], "para"),  # 4-nitrobenzylidenemalononitrile
    "A21": ("NMe2", ["malononitrile"], "para"),     # 4-(dimethylamino)benzylidenemalononitrile
}

FIELDNAMES = ["anchor_id", "name", "smiles", "lmax_nm", "n_conj_path", "gap_eV", "BLA_A",
              "ct_dist_A", "donor_present", "sum_sigma_p_donor", "acceptor_present",
              "sum_sigma_p_acceptor", "n_backbone_tors", "backbone_dihedral_rmsd",
              "solvent_pi_star", "para_flag", "meta_flag", "ortho_flag", "provenance"]


def rmsd_from_xyz(smi, xyz_path):
    mh = Chem.AddHs(Chem.MolFromSmiles(smi))
    if mh.GetNumConformers() == 0:
        mh.AddConformer(Chem.Conformer(mh.GetNumAtoms()))
    conf = mh.GetConformer()
    atoms = X.read_xyz(xyz_path)
    if len(atoms) != mh.GetNumAtoms():
        return float("nan"), 0
    for i, (sym, x, y, z) in enumerate(atoms):
        conf.SetAtomPosition(i, (x, y, z))
    return D.backbone_torsions(mh)


def main():
    anchors = list(csv.DictReader(open(os.path.join(ROOT, "data", "anchors.csv"))))
    rows = []
    for r in anchors:
        aid = r["anchor_id"]; smi = r["smiles"]
        wd = os.path.join(WORK, aid)
        os.makedirs(wd, exist_ok=True)
        mh, notes = X.embed_and_opt(smi, wd)
        in_xyz = os.path.join(wd, "in.xyz")
        X.write_xyz(mh, in_xyz)
        p = subprocess.run([X.XTB, "in.xyz", "--gfn2", "--opt", "--molden"], cwd=wd,
                           capture_output=True, text=True, encoding="utf-8",
                           errors="replace", timeout=600)
        homo, lumo, gap_sum = X.parse_orbitals(p.stdout)
        gap = (lumo - homo) if (homo is not None and lumo is not None) else float("nan")
        if gap_sum is not None and abs(gap - gap_sum) > 0.02:
            gap = gap_sum
        # cross-check vs anchors.csv stored gap
        stored = r["gap_eV_xtb"]
        if stored and gap == gap and abs(gap - float(stored)) > 0.02:
            print(f"  {aid} gap mismatch stored={stored} rerun={gap:.4f} (kept rerun)")
        final_xyz = os.path.join(wd, "xtbopt.xyz")
        bla = X.compute_bla(smi, final_xyz) if os.path.exists(final_xyz) else float("nan")
        mp = os.path.join(wd, "molden.input")
        ct = ""
        if os.path.exists(mp):
            try:
                ct = XM.parse_molden(mp)["ct_dist_A"]
            except Exception:
                pass
        rmsd, ntors = (float("nan"), 0)
        if os.path.exists(final_xyz):
            try:
                rmsd, ntors = rmsd_from_xyz(smi, final_xyz)
            except Exception:
                pass
        donor, accs, pattern = ASSIGN[aid]
        rows.append({
            "anchor_id": aid, "name": r["name"], "smiles": smi, "lmax_nm": r["lmax_nm"],
            "n_conj_path": conj_path_size(Chem.MolFromSmiles(smi)),
            "gap_eV": round(gap, 4) if gap == gap else "",
            "BLA_A": round(bla, 4) if bla == bla else "",
            "ct_dist_A": ct,
            "donor_present": 1 if donor != "H" else 0,
            "sum_sigma_p_donor": D.SIGMA_P.get(donor, 0.0),
            "acceptor_present": 1 if accs else 0,
            "sum_sigma_p_acceptor": sum(D.SIGMA_P.get(a, 0.0) for a in accs),
            "n_backbone_tors": ntors,
            "backbone_dihedral_rmsd": round(rmsd, 3) if rmsd == rmsd else "",
            "solvent_pi_star": D.SOLVENT_PI_STAR,
            "para_flag": 1 if pattern in ("para", "para-like", "alpha,alpha") else 0,
            "meta_flag": 1 if pattern == "meta" else 0,
            "ortho_flag": 0,
            "provenance": "gap/BLA/ct/rmsd=xtb(computed); n_conj=RDKit(computed); donor/acceptor/flags=assigned(table); sigma_p=assumed(Hammett)",
        })
        print(f"{aid} {r['name'][:34]:34s} ncp={rows[-1]['n_conj_path']:3d} gap={rows[-1]['gap_eV']:>8} "
              f"BLA={rows[-1]['BLA_A']:>8} ct={ct:>8} rmsd={rows[-1]['backbone_dihedral_rmsd']:>7} tors={ntors}")
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDNAMES); w.writeheader(); w.writerows(rows)
    print(f"Wrote {len(rows)} anchor descriptors -> {OUT}")


if __name__ == "__main__":
    main()