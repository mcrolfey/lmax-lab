"""Phase 3: build data/anchors.csv — experimental lambda_max anchors (selection rule: data/anchor_rule.md).

Each row: name, class, SMILES, experimental lmax_nm (ANCHOR, cited), solvent/method,
source URL/DOI, confidence, plus COMPUTED xtb gap (GFN2-xTB) and Emax = 1239.84/lmax.
Provenance column marks every number: anchor(cited) / computed / assumed / estimated.
0 estimated rows (every lmax is a cited experimental value).
"""
import csv, os, subprocess, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import xtb_gaps as X
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "data", "anchors.csv")
WORK = os.path.join(ROOT, "data", "work_anchor")

# Values follow data/anchor_rule.md: longest-wavelength peak with e >= 1000, solvent named, source actually read.
# (id, name, class, smiles, lmax_nm, solvent/method, source, confidence)
PC = "PubChem experimental properties, CID "
ANCHORS = [
    ("A01", "Benzene", "oligoacene", "c1ccccc1", 203.5, "methanol (strong primary band)",
     "Lange's Handbook Table 7.14, base value, https://studfile.net/preview/408318/page:4/", "medium"),
    ("A02", "Naphthalene", "oligoacene", "c1ccc2ccccc2c1", 286, "alcohol, log e 3.59",
     PC + "931; same peak in cyclohexane (e 4029), https://omlc.org/spectra/PhotochemCAD/data/001-abs.txt", "high"),
    ("A03", "Anthracene", "oligoacene", "c1ccc2cc3ccccc3cc2c1", 376, "alcohol, log e 3.87",
     PC + "8418; https://omlc.org/spectra/PhotochemCAD/data/022-abs.txt", "high"),
    ("A04", "Tetracene", "oligoacene", "c1ccc2cc3cc4ccccc4cc3cc2c1", 475, "benzene, e 10000",
     "https://photochemcad.com/databases/common-compounds/polycyclic-aromatic-hydrocarbons/tetracene", "high"),
    ("A05", "Pentacene", "oligoacene", "c1ccc2cc3cc4cc5ccccc5cc4cc3cc2c1", 578, "dimethylformamide, e 7200",
     "https://photochemcad.com/databases/common-compounds/polycyclic-aromatic-hydrocarbons/pentacene", "high"),
    ("A07", "alpha-Terthiophene", "oligothiophene", "c1csc(-c2ccc(-c3cccs3)s2)c1", 357, "THF, e 23100",
     "Ulm dissertation Table 1 (literature value), https://oparu.uni-ulm.de/server/api/core/bitstreams/8c17f145-b1cf-4137-ba73-b96c652e62de/content", "high"),
    ("A10", "4-Nitroaniline", "nitroaniline", "Nc1ccc([N+](=O)[O-])cc1", 375, "alcohol, log e 4.19", PC + "7475", "high"),
    ("A11", "3-Nitroaniline", "nitroaniline", "Nc1cccc([N+](=O)[O-])c1", 374, "alcohol, log e 3.17", PC + "7423", "high"),
    ("A12", "4-Nitrophenol", "nitrophenol", "Oc1ccc([N+](=O)[O-])cc1", 310, "methanol, log e 4.00", PC + "980", "high"),
    ("A13", "N,N-Dimethyl-4-nitroaniline", "nitroaniline", "CN(C)c1ccc([N+](=O)[O-])cc1", 390,
     "methanol (25.641 kK); log e 4.3 (NIST)", "Molecules 2024, 29, 246, Table S1, https://doi.org/10.3390/molecules29010246", "high"),
    ("A14", "Azobenzene", "aminoazobenzene", "c1ccc(N=Nc2ccccc2)cc1", 319, "benzene, e 22386",
     "https://omlc.org/spectra/PhotochemCAD/data/117-abs.txt", "high"),
    ("A15", "4-Aminoazobenzene", "aminoazobenzene", "Nc1ccc(N=Nc2ccccc2)cc1", 384, "alcohol, log e 4.4", PC + "6051", "high"),
    ("A16", "4-Dimethylaminoazobenzene (butter yellow)", "aminoazobenzene",
     "CN(C)c1ccc(N=Nc2ccccc2)cc1", 410, "alcohol, log e 4.44", PC + "6053", "high"),
]
# Dropped by the rule. Ids are not reused.
DROPPED = {
    "A06": "2,2'-bithiophene: no solvent named (~303 nm)",
    "A08": "alpha-quaterthiophene: no solvent named (~392 nm); supplier page with chloroform value could not be read",
    "A09": "alpha-sexithiophene: no solvent named (~436 nm)",
    "A17": "methyl red: no solvent named (410 nm)",
    "A18": "malononitrile: only band is far below e = 1000 (log e 0.5)",
    "A19": "benzylidenemalononitrile: no readable source",
    "A20": "4-nitrobenzylidenemalononitrile: no readable source",
    "A21": "4-(dimethylamino)benzylidenemalononitrile: only a close analogue found",
}

FIELDNAMES = ["anchor_id", "name", "class", "smiles", "lmax_nm", "Emax_eV",
              "gap_eV_xtb", "solvent_method", "source", "confidence", "provenance"]


def xtb_gap(smiles, wd):
    mh, notes = X.embed_and_opt(smiles, wd)
    if mh is None:
        return float("nan"), notes
    os.makedirs(wd, exist_ok=True)
    in_xyz = os.path.join(wd, "in.xyz")
    X.write_xyz(mh, in_xyz)
    p = subprocess.run([X.XTB, "in.xyz", "--gfn2", "--opt"], cwd=wd,
                       capture_output=True, text=True, encoding="utf-8",
                       errors="replace", timeout=600)
    homo, lumo, gap_sum = X.parse_orbitals(p.stdout)
    if homo is None or lumo is None:
        return float("nan"), notes + f" rc{p.returncode}"
    g = lumo - homo
    if gap_sum is not None and abs(g - gap_sum) > 0.02:
        g = gap_sum
    return g, notes


def main():
    os.makedirs(WORK, exist_ok=True)
    rows = []
    t0 = time.time()
    for aid, name, cls, smi, lmax, solv, src, conf in ANCHORS:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            print(f"!! {name}: SMILES parse FAIL"); continue
        formula = Chem.rdMolDescriptors.CalcMolFormula(mol)
        g, notes = xtb_gap(smi, os.path.join(WORK, aid))
        rows.append({
            "anchor_id": aid, "name": name, "class": cls, "smiles": smi,
            "lmax_nm": lmax, "Emax_eV": round(1239.84 / lmax, 4),
            "gap_eV_xtb": (round(g, 4) if g == g else ""),
            "solvent_method": solv, "source": src, "confidence": conf,
            "provenance": f"lmax=anchor(cited,{conf}); Emax=computed(1239.84/lmax); gap=computed(xtb_gfn2){'(' + notes + ')' if notes else ''}",
        })
        print(f"{aid} {name:38s} {formula:14s} lmax={lmax:5} Emax={1239.84/lmax:.3f} "
              f"xtb_gap={g:.3f} eV  [{notes}]" if g == g else f"{aid} {name} gap FAIL {notes}")
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDNAMES); w.writeheader(); w.writerows(rows)
    print(f"\nWrote {len(rows)} anchors to {OUT}  (elapsed {time.time()-t0:.0f}s)")
    # quick stats
    import numpy as np
    gaps = [r["gap_eV_xtb"] for r in rows if r["gap_eV_xtb"] != ""]
    lmaxs = [r["lmax_nm"] for r in rows]
    print(f"lmax range: {min(lmaxs)}-{max(lmaxs)} nm ; xtb gap range: {min(gaps):.2f}-{max(gaps):.2f} eV")


if __name__ == "__main__":
    main()
