"""Phase 1: enumerate donor-pi-acceptor library -> data/library.csv

Molecule = donor - [linker] - core - acceptor (left-to-right SMILES concat).
Cores: benzene, biphenyl, thiophene, phenylene-vinylene, phenylene-ethynylene, diazine.
Donors: H, MeO, NH2, NMe2, NEt2, PhNH(anilino). Acceptors: NO2, CN, CHO, COOMe, malononitrile, CF3.
Linkers: direct, -CH=CH-, -C#C-, -N=N- (CH=C(CN)2 dropped: valence-5 as an
internal linker; covered by the malononitrile-arylidenemalononitrile acceptor).
Extension for H3: benzene core also gets meta pattern (1,3); others para/alpha-alpha.
Dedupe by canonical SMILES; keep n_conj_path >= 4 (largest conjugated-bond component).
"""
import csv, os, sys
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "data", "library.csv")

DONORS = {  # attach to following atom at rightmost atom; H = empty (no donor)
    "H": "", "MeO": "CO", "NH2": "N", "NMe2": "CN(C)", "NEt2": "CCN(CC)",
    "PhNH": "c1ccccc1N",  # N must be the rightmost atom: Ph-NH-Ar (anilino)
}
ACCEPTORS = {  # attach to preceding ring atom at leftmost atom
    "NO2": "[N+](=O)[O-]", "CN": "C#N", "CHO": "C=O", "COOMe": "C(=O)OC",
    # malononitrile acceptor as arylidene Ar-CH=C(CN)2 (parses on all cores;
    # the quinoid methide =C(CN)2 fails RDKit kekulization on benzene rings)
    "malononitrile": "C=C(C#N)C#N",
    "CF3": "C(F)(F)F",
}
# CH=C(CN)2 linker dropped: as an internal linker it needs the malononitrile
# carbon to carry =CH + 2 CN + core = valence 5 (impossible). Its chemistry is
# covered by the malononitrile acceptor (arylidenemalononitrile) instead.
LINKERS = {"direct": "", "vinylene": "C=C", "ethynylene": "C#C",
           "azo": "N=N"}

CORES = {  # templates with {D},{L},{A} slots; (name, template, patterns)
    "benzene": ("{D}{L}c1ccc({A})cc1", ["para"]),
    "benzene_meta": ("{D}{L}c1cccc({A})c1", ["meta"]),
    "biphenyl": ("{D}{L}c1ccc(-c2ccc({A})cc2)cc1", ["para"]),
    "thiophene": ("{D}{L}c1ccc({A})s1", ["alpha,alpha"]),  # 2,5-disubstituted
    "phenylene_vinylene": ("{D}{L}c1ccc(/C=C/c2ccc({A})cc2)cc1", ["para"]),
    "phenylene_ethynylene": ("{D}{L}c1ccc(-C#C-c2ccc({A})cc2)cc1", ["para"]),
    "diazine": ("{D}{L}c1ncc({A})cn1", ["para-like"]),  # pyrimidine, D on C2 / A on C5
}

def conj_path_size(mol):
    """Atoms in largest component of the conjugated-bond graph."""
    adj = {a.GetIdx(): set() for a in mol.GetAtoms()}
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        bt = str(b.GetBondType())
        if bt in ("DOUBLE", "TRIPLE", "AROMATIC"):
            adj[i].add(j); adj[j].add(i)
        else:  # SINGLE: conjugated only between sp2/sp atoms (e.g. biaryl, enamine)
            hi = mol.GetAtomWithIdx(i).GetHybridization()
            hj = mol.GetAtomWithIdx(j).GetHybridization()
            if hi in (Chem.HybridizationType.SP2, Chem.HybridizationType.SP) and \
               hj in (Chem.HybridizationType.SP2, Chem.HybridizationType.SP):
                adj[i].add(j); adj[j].add(i)
    seen, best = set(), 0
    for start in adj:
        if start in seen: continue
        stack, comp = [start], {start}
        while stack:
            n = stack.pop()
            for m in adj[n]:
                if m not in comp:
                    comp.add(m); stack.append(m)
        seen |= comp
        best = max(best, len(comp))
    return best

def main():
    rows, invalid, dupes = [], 0, 0
    seen_smiles = {}
    for core_name, (tmpl, patterns) in CORES.items():
        for pattern in patterns:
            for dname, dfrag in DONORS.items():
                for aname, afrag in ACCEPTORS.items():
                    for lname, lfrag in LINKERS.items():
                        smi = tmpl.format(D=dfrag, L=lfrag, A=afrag)
                        mol = Chem.MolFromSmiles(smi)
                        if mol is None:
                            invalid += 1; continue
                        can = Chem.MolToSmiles(mol)
                        if can in seen_smiles:
                            dupes += 1; continue
                        ncp = conj_path_size(Chem.AddHs(mol))
                        if ncp < 4:
                            continue
                        seen_smiles[can] = True
                        mw = Chem.rdMolDescriptors.CalcExactMolWt(mol)
                        rows.append({
                            "id": f"L{len(rows)+1:04d}", "canonical_smiles": can,
                            "core": core_name.replace("_meta", ""), "pattern": pattern,
                            "donor": dname, "acceptor": aname, "linker": lname,
                            "n_conj_path": ncp, "mw_g_mol": round(mw, 3),
                        })
    # Bemis-Murcko scaffold per molecule (for split + diversity later)
    for r in rows:
        m = Chem.MolFromSmiles(r["canonical_smiles"])
        sc = MurckoScaffold.GetScaffoldForMol(m)
        r["scaffold"] = Chem.MolToSmiles(sc) if sc else ""

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)

    from collections import Counter
    print(f"library rows={len(rows)}  invalid_smiles_dropped={invalid}  dupes_dropped={dupes}")
    print("cores:", dict(Counter(r["core"] for r in rows)))
    print("donors:", dict(Counter(r["donor"] for r in rows)))
    print("acceptors:", dict(Counter(r["acceptor"] for r in rows)))
    print("linkers:", dict(Counter(r["linker"] for r in rows)))
    print("distinct scaffolds:", len(set(r["scaffold"] for r in rows)))

if __name__ == "__main__":
    from rdkit.Chem.Scaffolds import MurckoScaffold
    main()
