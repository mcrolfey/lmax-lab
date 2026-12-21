"""Phase 5: data/descriptors.csv — one row per library molecule.

Descriptors (each with a one-line physical reason; full dict in data/descriptor_rationale.md):
  n_conj_path          atoms in largest conjugated component; longer path -> smaller gap -> red shift
  gap_eV               GFN2-xTB Kohn-Sham gap; proxy for excitation energy (calibrated to lmax)
  BLA_A                mean(R_single)-mean(R_double) on the conjugated backbone; planarity/delocalization
  ct_dist_A            HOMO/LUMO heavy-atom density centroid separation (CT index); big -> charge-transfer character
  donor_present        donor group on the core (raises HOMO)
  sum_sigma_p_donor    Hammett sigma_p of donor group (stronger donor -> red shift)
  acceptor_present     acceptor group on the core (lowers LUMO)
  sum_sigma_p_acceptor Hammett sigma_p of acceptor group (stronger acceptor -> red shift)
  n_backbone_tors     count of ring-sp2 / ring-ring backbone bonds that can twist out of plane
  backbone_dihedral_rmsd  RMS twist-from-planarity (deg) of those backbone dihedrals; twist -> blue shift
  solvent_pi_star     Kamlet-Taft pi* of the measurement solvent (ICT band is solvatochromic; assumed EtOH 0.60)
  para_flag / meta_flag / ortho_flag  substitution topology (H3: para conjugates, meta cross-conjugates)

Provenance: n_conj_path=library(computed); gap/BLA=xtb_gfn2(computed); ct=xtb_molden(computed, heavy-atom
approx); sigma_p=assumed(standard Hammett table); solvent_pi_star=assumed(EtOH); flags=library(computed).
"""
import csv, math, os, sys
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolTransforms
RDLogger.DisableLog("rdApp.*")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LIB = os.path.join(ROOT, "data", "library.csv")
GAP = os.path.join(ROOT, "data", "gap.csv")
CT = os.path.join(ROOT, "data", "ct.csv")
GEOM = os.path.join(ROOT, "data", "geom")
OUT = os.path.join(ROOT, "data", "descriptors.csv")

# --- assumed Hammett sigma_p (standard table; documented) ---
SIGMA_P = {
    "H": 0.00, "MeO": -0.27, "NH2": -0.66, "NMe2": -0.83, "NEt2": -0.83, "PhNH": -0.70,
    "NO2": 0.78, "CN": 0.66, "CHO": 0.42, "COOMe": 0.45, "malononitrile": 0.70, "CF3": 0.43,
}
SOLVENT_PI_STAR = 0.60  # EtOH, assumed constant (matches p-NNA anchor solvent)

FIELDNAMES = ["id", "canonical_smiles", "n_conj_path", "gap_eV", "BLA_A", "ct_dist_A",
              "donor_present", "sum_sigma_p_donor", "acceptor_present", "sum_sigma_p_acceptor",
              "n_backbone_tors", "backbone_dihedral_rmsd", "solvent_pi_star",
              "para_flag", "meta_flag", "ortho_flag", "provenance"]


def backbone_torsions(mol):
    """Ring-sp2 and ring-ring backbone bonds -> list of twist-from-planarity deviations (deg)."""
    conf = mol.GetConformer()
    tors = []
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        ai, aj = mol.GetAtomWithIdx(i), mol.GetAtomWithIdx(j)
        ri, rj = ai.IsInRing(), aj.IsInRing()
        hi = str(ai.GetHybridization()); hj = str(aj.GetHybridization())
        sp = lambda h: h in ("SP2", "SP")
        # ring-ring (biaryl): both in ring, single bond, sp2/sp
        if ri and rj and str(b.GetBondType()) == "SINGLE" and sp(hi) and sp(hj):
            tors.append(twist(conf, mol, i, j))
        # ring-sp2 (Ar-linker / Ar-acceptor / Ar-NHPh): one in ring, other sp2/sp, not in ring
        elif (ri ^ rj) and sp(hi) and sp(hj):
            ring_i, ring_j = (i, j) if ri else (j, i)
            tors.append(twist(conf, mol, ring_i, ring_j))
    if not tors:
        return float("nan"), 0
    return float(np.sqrt(np.mean(np.array(tors) ** 2))), len(tors)


def twist(conf, mol, ring_idx, other_idx):
    """Max twist-from-planarity over ortho choices of the ring atom, in degrees."""
    ra = mol.GetAtomWithIdx(ring_idx)
    orthos = [n.GetIdx() for n in ra.GetNeighbors()
              if mol.GetAtomWithIdx(n.GetIdx()).IsInRing() and n.GetIdx() != other_idx]
    far = other_idx
    far_far = None
    fo = mol.GetAtomWithIdx(far).GetNeighbors()
    for n in fo:
        if n.GetIdx() != ring_idx:
            far_far = n.GetIdx(); break
    if far_far is None:
        return 0.0
    best = 0.0
    for o in orthos:
        d = math.degrees(rdMolTransforms.GetDihedralRad(conf, o, ring_idx, far, far_far))
        dev = min(abs(d), 180 - abs(d))
        best = max(best, dev)
    return best


def main():
    lib = {r["id"]: r for r in csv.DictReader(open(LIB)) if r["id"] != "id"}
    gaps = {r["id"]: r for r in csv.DictReader(open(GAP)) if r["id"] != "id"}
    ct = {}
    if os.path.exists(CT):
        ct = {r["id"]: r for r in csv.DictReader(open(CT)) if r["ct_dist_A"] != ""}
    else:
        print("WARNING: data/ct.csv missing -> ct_dist_A left empty (run xtb_molden.py first)")

    rows = []
    n_tors_fail = 0
    for lid, r in lib.items():
        g = gaps.get(lid, {})
        smi = r["canonical_smiles"]
        donor = r["donor"]; acc = r["acceptor"]
        # build mol from SMILES (bond orders/aromaticity), attach xyz coords as conformer
        mol3d = None
        xyz = os.path.join(GEOM, lid + ".xyz")
        try:
            mh = Chem.AddHs(Chem.MolFromSmiles(smi))
            if mh.GetNumConformers() == 0:
                mh.AddConformer(Chem.Conformer(mh.GetNumAtoms()))
            conf = mh.GetConformer()  # refetch: AddConformer may copy
            lines = [ln for ln in open(xyz).read().splitlines() if ln.strip()]
            pts = [ln.split()[1:4] for ln in lines[2:]]
            for k, p in enumerate(pts):
                conf.SetAtomPosition(k, (float(p[0]), float(p[1]), float(p[2])))
            mol3d = mh
        except Exception:
            mol3d = None
        rmsd, ntors = (float("nan"), 0)
        if mol3d is not None:
            try:
                rmsd, ntors = backbone_torsions(mol3d)
            except Exception:
                n_tors_fail += 1
        rows.append({
            "id": lid, "canonical_smiles": smi,
            "n_conj_path": r["n_conj_path"],
            "gap_eV": g.get("gap_eV", ""), "BLA_A": g.get("BLA_A", ""),
            "ct_dist_A": ct.get(lid, {}).get("ct_dist_A", ""),
            "donor_present": 1 if donor != "H" else 0,
            "sum_sigma_p_donor": SIGMA_P.get(donor, 0.0),
            "acceptor_present": 1 if acc != "H" else 0,
            "sum_sigma_p_acceptor": SIGMA_P.get(acc, 0.0),
            "n_backbone_tors": ntors,
            "backbone_dihedral_rmsd": (round(rmsd, 3) if rmsd == rmsd else ""),
            "solvent_pi_star": SOLVENT_PI_STAR,
            "para_flag": 1 if r["pattern"] in ("para", "para-like", "alpha,alpha") else 0,
            "meta_flag": 1 if r["pattern"] == "meta" else 0,
            "ortho_flag": 0,  # no ortho pattern enumerated (library limitation; documented)
            "provenance": "n_conj_path=library(computed); gap/BLA=xtb_gfn2(computed); "
                          "ct=xtb_molden(computed,heavy-atom approx); sigma_p=assumed(Hammett table); "
                          "solvent_pi_star=assumed(EtOH 0.60); flags=library(computed)",
        })
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDNAMES); w.writeheader(); w.writerows(rows)
    n_ct = sum(1 for r in rows if r["ct_dist_A"] != "")
    n_rmsd = sum(1 for r in rows if r["backbone_dihedral_rmsd"] != "")
    print(f"Wrote {len(rows)} descriptors -> {OUT}")
    print(f"ct_dist_A filled: {n_ct}/{len(rows)}; backbone_rmsd filled: {n_rmsd}/{len(rows)}; torsion-parse fails: {n_tors_fail}")


if __name__ == "__main__":
    main()