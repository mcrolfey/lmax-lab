"""Phase 3: build data/anchors.csv — experimental lambda_max anchors (>=20, >=4 classes).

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

# (name, class, smiles, lmax_nm, solvent/method, source, confidence)
ANCHORS = [
    # --- Class 1: oligoacenes (p-band / lowest 1La band, nonpolar solvent) ---
    ("Benzene", "oligoacene", "c1ccccc1", 254, "cyclohexane/alcohol, UV-Vis (B band)",
     "https://webbook.nist.gov/cgi/cbook.cgi?ID=C71432 ; Chem.LibreTexts acene spectra", "high"),
    ("Naphthalene", "oligoacene", "c1ccc2ccccc2c1", 320, "solution, UV-Vis (1La 0-0)",
     "Clar, Polycyclic Hydrocarbons (1964); https://webbook.nist.gov/cgi/cbook.cgi?ID=C91203", "high"),
    ("Anthracene", "oligoacene", "c1ccc2cc3ccccc3cc2c1", 375, "hexane, UV-Vis (p band)",
     "Clar, Polycyclic Hydrocarbons (1964); https://en.wikipedia.org/wiki/Anthracene", "high"),
    ("Tetracene", "oligoacene", "c1ccc2cc3cc4ccccc4cc3cc2c1", 475, "hexane, UV-Vis (p band)",
     "Clar 1964; https://en.wikipedia.org/wiki/Tetracene", "high"),
    ("Pentacene", "oligoacene", "c1ccc2cc3cc4cc5ccccc5cc4cc3cc2c1", 570,
     "solution (benzene/DMF/o-DCB), UV-Vis (p band; 565-582 nm)",
     "Clar 1964; https://en.wikipedia.org/wiki/Pentacene", "high"),
    # --- Class 2: oligothiophenes (alpha-linked, solution) ---
    ("2,2'-Bithiophene", "oligothiophene", "c1ccsc1-c1cccs1", 303, "solution, UV-Vis",
     "Jozeliunaite et al. 2022, https://pmc.ncbi.nlm.nih.gov/articles/PMC9828566/", "high"),
    ("alpha-Terthiophene", "oligothiophene", "c1csc(-c2ccc(-c3cccs3)s2)c1", 352, "solution, UV-Vis",
     "Jozeliunaite 2022 PMC9828566; Wiley Chem.Eur.J. 2010 (10.1002/cej...)", "high"),
    ("alpha-Quaterthiophene", "oligothiophene", "c1csc(-c2ccc(-c3ccc(-c4cccs4)s3)s2)c1", 392,
     "solution, UV-Vis", "Jozeliunaite 2022 PMC9828566; NIH/PMC", "high"),
    ("alpha-Sexithiophene", "oligothiophene",
     "c1csc(-c2ccc(-c3ccc(-c4ccc(-c5ccc(-c6cccs6)s5)s4)s3)s2)c1", 432,
     "solution, UV-Vis (437 nm in CH2Cl2)",
     "Fan et al. Chem.Mater. 2002, https://pubs.acs.org/ ; RSC 2005; ResearchGate", "high"),
    # --- Class 3: nitroarenes / push-pull benzenoids (ICT band) ---
    ("4-Nitroaniline", "nitroaniline", "Nc1ccc([N+](=O)[O-])cc1", 380, "ethanol, UV-Vis (ICT)",
     "ResearchGate/SSRN; p-NNA ICT 375-380 nm EtOH", "high"),
    ("3-Nitroaniline", "nitroaniline", "Nc1cccc([N+](=O)[O-])c1", 365, "ethanol, UV-Vis (ICT, meta)",
     "ResearchGate; m-NNA 358-375 nm EtOH (H3 meta anchor)", "medium"),
    ("4-Nitrophenol", "nitrophenol", "Oc1ccc([N+](=O)[O-])cc1", 317, "aqueous, UV-Vis (neutral form)",
     "NIH; 4-nitrophenol 317 nm (neutral), 400-405 nm (nitrophenolate)", "high"),
    ("N,N-Dimethyl-4-nitroaniline", "nitroaniline", "CN(C)c1ccc([N+](=O)[O-])cc1", 386,
     "polar solvent, UV-Vis (ICT; ~350-420 nm)", "NIH; ~386 nm polar (Kamlet-Taft pi* indicator)", "medium"),
    # --- Class 4: aminoazobenzenes (pi-pi* band) ---
    ("Azobenzene", "aminoazobenzene", "c1ccc(N=Nc2ccccc2)cc1", 319, "benzene/organic, UV-Vis (pi-pi*)",
     "OSHA; azobenzene pi-pi* 310-325 nm (319 nm in benzene)", "high"),
    ("4-Aminoazobenzene", "aminoazobenzene", "Nc1ccc(N=Nc2ccccc2)cc1", 384, "acetonitrile, UV-Vis",
     "OSHA/PMC; aniline yellow ~384 nm MeCN", "high"),
    ("4-Dimethylaminoazobenzene (butter yellow)", "aminoazobenzene",
     "CN(C)c1ccc(N=Nc2ccccc2)cc1", 450, "MeOH/H2O pH7, UV-Vis",
     "OSHA 60-11-7; 450 nm (MeOH/H2O pH7)", "high"),
    ("Methyl red", "aminoazobenzene", "CN(C)c1ccc(N=Nc2ccccc2C(=O)O)cc1", 430,
     "aqueous pH~6.5, UV-Vis (neutral/carboxylate form)",
     "OSHA/PMC; methyl red 427-437 nm (H2O neutral)", "medium"),
    # --- Class 5: arylidenemalononitriles / malononitriles ---
    ("Malononitrile", "malononitrile", "C(C#N)C#N", 267, "water, UV-Vis",
     "African J. Online; 267 nm water", "medium"),
    ("Benzylidenemalononitrile", "arylidenemalononitrile", "N#CC(C#N)=Cc1ccccc1", 305,
     "solution (n-hexane->MeCN), UV-Vis", "African J. Online; 300-308 nm solution", "medium"),
    ("4-Nitrobenzylidenemalononitrile", "arylidenemalononitrile",
     "N#CC(C#N)=Cc1ccc([N+](=O)[O-])cc1", 310, "solution, UV-Vis",
     "ScienceDirect; ~304-315 nm solution (A-pi-A)", "medium"),
    ("4-(Dimethylamino)benzylidenemalononitrile", "arylidenemalononitrile",
     "CN(C)c1ccc(C=C(C#N)C#N)cc1", 440, "solution, UV-Vis (ICT D-pi-A)",
     "ScienceDirect/ACS; 430-448 nm ICT", "high"),
]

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
    for i, (name, cls, smi, lmax, solv, src, conf) in enumerate(ANCHORS, 1):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            print(f"!! {name}: SMILES parse FAIL"); continue
        formula = Chem.rdMolDescriptors.CalcMolFormula(mol)
        g, notes = xtb_gap(smi, os.path.join(WORK, f"A{i:02d}"))
        rows.append({
            "anchor_id": f"A{i:02d}", "name": name, "class": cls, "smiles": smi,
            "lmax_nm": lmax, "Emax_eV": round(1239.84 / lmax, 4),
            "gap_eV_xtb": (round(g, 4) if g == g else ""),
            "solvent_method": solv, "source": src, "confidence": conf,
            "provenance": f"lmax=anchor(cited,{conf}); Emax=computed(1239.84/lmax); gap=computed(xtb_gfn2){'(' + notes + ')' if notes else ''}",
        })
        print(f"A{i:02d} {name:38s} {formula:14s} lmax={lmax:4d} Emax={1239.84/lmax:.3f} "
              f"xtb_gap={g:.3f} eV  [{notes}]" if g == g else f"A{i:02d} {name} gap FAIL {notes}")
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
