"""Phase 2: GFN2-xTB HOMO/LUMO gaps + BLA for every library molecule.

Cascade (logged per molecule in data/gap.csv, column `method`):
  1. RDKit ETKDGv3 (seed=42) embed + MMFF optimize -> xyz
  2. bin/xtb.exe <xyz> --gfn2 --opt  (one workdir per molecule, stdout captured)
     - HOMO/LUMO parsed from the LAST orbital-energy table in stdout
       (verified format: `N  occ  E/Eh  E/eV  (HOMO)/(LUMO)`);
       cross-checked against the `HOMO-LUMO GAP ... eV` summary line.
     - converged  <=> rc==0 AND .xtboptok exists AND HOMO/LUMO parsed
     - final geometry xtbopt.xyz -> data/geom/<id>.xyz (used later for dihedrals)
     - BLA = mean(R_single) - mean(R_double) over bonds of the largest
       conjugated component (Kekule-classified; triple bonds excluded).
  3. Fallback A (xtb fail): Huckel, Streitwieser-style params, beta = -2.8 eV
     (h: C 0, N_amino -0.7, N_sp2_1e +0.5, O_ether -0.5, S 0; pi-e counts
     C=1, amine-N=2, pyridine/azo/nitrile-N=1, ether-O=2, S=2).
  4. Fallback B (no geometry at all): RDKit+ETKDG+MMFF geometry-only, gap=NaN.

Resume: skips ids already present in data/gap.csv. Writes incrementally.
"""
import csv, os, re, shutil, subprocess, sys, time, random
from multiprocessing import Pool
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
RDLogger.DisableLog("rdApp.*")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
XTB = os.path.join(ROOT, "bin", "xtb.exe")
LIB = os.path.join(ROOT, "data", "library.csv")
GAP = os.path.join(ROOT, "data", "gap.csv")
GEOM_DIR = os.path.join(ROOT, "data", "geom")
WORK_ROOT = os.path.join(ROOT, "data", "work")
SEED = 42
BETA = -2.8  # eV, Huckel resonance integral (Streitwieser convention)

H_PARAMS = {  # h_i in H_ii = h_i * beta (beta < 0); Streitwieser-style, ASSUMED
    "C": 0.0, "N_amino": -0.7, "N_sp2_1e": 0.5, "O_ether": -0.5, "S": 0.0,
}

FIELDNAMES = ["id", "canonical_smiles", "core", "donor", "acceptor", "linker",
              "pattern", "n_conj_path", "method", "converged", "HOMO_eV",
              "LUMO_eV", "gap_eV", "BLA_A", "runtime_s", "notes"]


def conj_component(mol):
    """Atoms in the largest conjugated-bond component (double/triple/aromatic,
    or single between sp2/sp atoms). Returns (adj dict, atom set)."""
    adj = {a.GetIdx(): set() for a in mol.GetAtoms()}
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        bt = str(b.GetBondType())
        if bt in ("DOUBLE", "TRIPLE", "AROMATIC"):
            adj[i].add(j); adj[j].add(i)
        else:
            hi = mol.GetAtomWithIdx(i).GetHybridization()
            hj = mol.GetAtomWithIdx(j).GetHybridization()
            if hi in (Chem.HybridizationType.SP2, Chem.HybridizationType.SP) \
               and hj in (Chem.HybridizationType.SP2, Chem.HybridizationType.SP):
                adj[i].add(j); adj[j].add(i)
    seen, best = set(), set()
    for start in adj:
        if start in seen:
            continue
        stack, comp = [start], {start}
        while stack:
            n = stack.pop()
            for m in adj[n]:
                if m not in comp:
                    comp.add(m); stack.append(m)
        seen |= comp
        if len(comp) > len(best):
            best = comp
    return adj, best


def write_xyz(mh, path, comment="lmax-lab"):
    conf = mh.GetConformer()
    # xtb's xyz reader REQUIRES a comment line after the atom-count line
    # (verified: without it the first geometry line is eaten as the comment)
    lines = [str(mh.GetNumAtoms()), comment]
    for atom in mh.GetAtoms():
        p = conf.GetAtomPosition(atom.GetIdx())
        lines.append(f"{atom.GetSymbol()} {p.x:.6f} {p.y:.6f} {p.z:.6f}")
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")


def read_xyz(path):
    """-> list[(symbol, x, y, z)] in file order. Skips count/comment lines."""
    out = []
    with open(path) as f:
        for l in f:
            t = l.split()
            if len(t) == 4 and t[0].isalpha():
                try:
                    out.append((t[0], float(t[1]), float(t[2]), float(t[3])))
                except ValueError:
                    continue
    return out


def parse_orbitals(stdout_text):
    """(homo_eV, lumo_eV, gap_summary_eV) from xtb stdout; None if absent.
    Uses the LAST occurrence of each (final SCF after optimization)."""
    homos, lumos, gaps = [], [], []
    for line in stdout_text.splitlines():
        if "(HOMO)" in line:
            t = line.split()
            try:
                homos.append(float(t[-2]))
            except (ValueError, IndexError):
                pass
        if "(LUMO)" in line:
            t = line.split()
            try:
                lumos.append(float(t[-2]))
            except (ValueError, IndexError):
                pass
        m = re.search(r"HOMO-LUMO\s+GAP\s+([-+0-9.]+)\s+eV", line, re.IGNORECASE)
        if m:
            gaps.append(float(m.group(1)))
    homo = homos[-1] if homos else None
    lumo = lumos[-1] if lumos else None
    gap_sum = gaps[-1] if gaps else None
    return homo, lumo, gap_sum


def compute_bla(smiles, xyz_path):
    """BLA = mean(R_single) - mean(R_double) over the largest conjugated
    component, using the optimized geometry. NaN if undefined."""
    mol = Chem.MolFromSmiles(smiles)
    mh = Chem.AddHs(mol)
    atoms = read_xyz(xyz_path)
    if len(atoms) != mh.GetNumAtoms():
        return float("nan")
    conf = Chem.Conformer(mh.GetNumAtoms())
    for i, (sym, x, y, z) in enumerate(atoms):
        conf.SetAtomPosition(i, (x, y, z))
    mh.RemoveAllConformers()
    mh.AddConformer(conf, assignId=True)
    Chem.Kekulize(mh, clearAromaticFlags=False)
    adj, comp = conj_component(mh)
    singles, doubles = [], []
    for b in mh.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i not in comp or j not in comp:
            continue
        bt = str(b.GetBondType())
        r = float(np.linalg.norm(np.array(atoms[i][1:]) - np.array(atoms[j][1:])))
        if bt == "SINGLE":
            singles.append(r)
        elif bt == "DOUBLE":
            doubles.append(r)
    if not singles or not doubles:
        return float("nan")
    return float(np.mean(singles) - np.mean(doubles))


def huckel_gap(mol):
    """Fallback A: Huckel on the conjugated graph. beta = -2.8 eV."""
    adj, comp = conj_component(mol)
    if not comp:
        return float("nan"), 0
    idx = sorted(comp)
    pos = {a: k for k, a in enumerate(idx)}
    n = len(idx)
    H = np.zeros((n, n))
    nelec = 0
    for a in idx:
        at = mol.GetAtomWithIdx(a)
        sym = at.GetSymbol()
        if sym == "C":
            h, ne = 0.0, 1
        elif sym == "N":
            # amine donor (2 e lone pair) vs pyridine/azo/nitrile (1 e)
            heavy = sum(1 for nb in at.GetNeighbors() if nb.GetIdx() in comp)
            nh = sum(1 for nb in at.GetNeighbors() if nb.GetSymbol() == "H")
            if nh > 0 or heavy >= 3:
                h, ne = H_PARAMS["N_amino"], 2
            else:
                h, ne = H_PARAMS["N_sp2_1e"], 1
        elif sym == "O":
            h, ne = H_PARAMS["O_ether"], 2
        elif sym == "S":
            h, ne = H_PARAMS["S"], 2
        else:
            h, ne = 0.0, 1
        H[pos[a], pos[a]] = h * BETA
        nelec += ne
    for i in idx:
        for j in adj[i]:
            if j in pos:
                H[pos[i], pos[j]] = BETA
                H[pos[j], pos[i]] = BETA
    eig = np.sort(np.linalg.eigvalsh(H))
    nocc = nelec // 2
    if nocc < 1 or nocc > n - 1:
        return float("nan"), nelec
    homo = eig[nocc - 1]
    lumo = eig[nocc]
    return float(lumo - homo), nelec


def embed_and_opt(smi, workdir):
    """-> (mh with conformer, notes) or (None, notes)."""
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None, "smiles_unparseable"
    mh = Chem.AddHs(mol)
    notes = []
    for seed_try in (SEED, SEED + 1):
        params = AllChem.ETKDGv3()
        params.randomSeed = seed_try
        params.useRandomCoords = (seed_try != SEED)
        res = AllChem.EmbedMolecule(mh, params)
        if res == 0:
            break
        notes.append(f"embed_seed{seed_try}_fail")
    else:
        # last resort: random coords
        params = AllChem.ETKDGv3()
        params.useRandomCoords = True
        res = AllChem.EmbedMolecule(mh, params)
        if res != 0:
            return None, ";".join(notes + ["embed_all_fail"])
    mm = AllChem.MMFFOptimizeMolecule(mh, maxIters=500)
    if mm != 0:
        notes.append("mmff_not_converged")
    return mh, ";".join(notes)


def worker(task):
    row, smi, workdir = task
    t0 = time.time()
    result = {k: row.get(k, "") for k in FIELDNAMES}
    result["canonical_smiles"] = smi
    result["method"] = ""
    result["converged"] = ""
    result["HOMO_eV"] = ""
    result["LUMO_eV"] = ""
    result["gap_eV"] = ""
    result["BLA_A"] = ""
    result["runtime_s"] = ""
    result["notes"] = ""
    notes = []

    mh, notes0 = embed_and_opt(smi, workdir)
    if notes0:
        notes.append(notes0)
    if mh is not None:
        os.makedirs(workdir, exist_ok=True)
        in_xyz = os.path.join(workdir, "in.xyz")
        write_xyz(mh, in_xyz)
        try:
            proc = subprocess.run([XTB, "in.xyz", "--gfn2", "--opt"],
                                  cwd=workdir, capture_output=True, text=True,
                                  encoding="utf-8", errors="replace",
                                  timeout=900)
            stdout = proc.stdout
            rc = proc.returncode
        except subprocess.TimeoutExpired:
            stdout, rc = "", -1
            notes.append("xtb_timeout")
        result["runtime_s"] = f"{time.time() - t0:.2f}"
        homo, lumo, gap_sum = parse_orbitals(stdout)
        opt_ok = os.path.exists(os.path.join(workdir, "xtbopt.xyz"))
        tok = os.path.exists(os.path.join(workdir, ".xtboptok"))
        if rc == 0 and homo is not None and lumo is not None:
            result["method"] = "xtb_gfn2"
            result["converged"] = bool(tok)
            result["HOMO_eV"] = f"{homo:.4f}"
            result["LUMO_eV"] = f"{lumo:.4f}"
            result["gap_eV"] = f"{lumo - homo:.4f}"
            if gap_sum is not None and abs((lumo - homo) - gap_sum) > 0.02:
                notes.append(f"gap_summary_mismatch({gap_sum})")
                result["gap_eV"] = f"{gap_sum:.4f}"
            if opt_ok:
                os.makedirs(GEOM_DIR, exist_ok=True)
                shutil.copy(os.path.join(workdir, "xtbopt.xyz"),
                            os.path.join(GEOM_DIR, f"{row['id']}.xyz"))
                try:
                    result["BLA_A"] = f"{compute_bla(smi, os.path.join(workdir, 'xtbopt.xyz')):.4f}"
                except Exception as e:
                    notes.append(f"bla_fail:{type(e).__name__}")
            if rc != 0:
                notes.append(f"rc{rc}")
        else:
            # Fallback A: Huckel on the (MMFF) geometry graph
            g, ne = huckel_gap(mh)
            result["method"] = "huckel"
            result["converged"] = ""
            result["gap_eV"] = f"{g:.4f}" if g == g else ""
            notes.append(f"xtb_fail_rc{rc}_npi{ne}")
            if opt_ok:
                os.makedirs(GEOM_DIR, exist_ok=True)
                shutil.copy(os.path.join(workdir, "xtbopt.xyz"),
                            os.path.join(GEOM_DIR, f"{row['id']}.xyz"))
        shutil.rmtree(workdir, ignore_errors=True)
    else:
        # Fallback B: geometry-only (no embedding) -> gap NaN
        result["method"] = "geom_only"
        result["converged"] = ""
        result["gap_eV"] = ""
        result["BLA_A"] = ""
        notes.append("no_geometry")
    result["notes"] = ";".join(n for n in notes if n)
    return result


def main():
    os.makedirs(GEOM_DIR, exist_ok=True)
    os.makedirs(WORK_ROOT, exist_ok=True)
    with open(LIB) as f:
        lib = list(csv.DictReader(f))
    done = set()
    if os.path.exists(GAP):
        with open(GAP) as f:
            done = {r["id"] for r in csv.DictReader(f)}
    tasks = []
    for r in lib:
        if r["id"] in done:
            continue
        wd = os.path.join(WORK_ROOT, r["id"])
        tasks.append((r, r["canonical_smiles"], wd))
    print(f"library={len(lib)} already_done={len(done)} todo={len(tasks)}")
    if not tasks:
        return
    n_workers = min(14, os.cpu_count() or 4)
    t0 = time.time()
    n_xtb = n_huckel = n_geom = n_conv = 0
    with open(GAP, "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDNAMES)
        if not done:
            w.writeheader()
        for k, res in enumerate(pool_imap(tasks, n_workers)):
            w.writerow(res); f.flush()
            if res["method"] == "xtb_gfn2":
                n_xtb += 1
                if res["converged"] in (True, "True", "true", "1"):
                    n_conv += 1
            elif res["method"] == "huckel":
                n_huckel += 1
            else:
                n_geom += 1
            if (k + 1) % 50 == 0:
                print(f"{k+1}/{len(tasks)} done  xtb={n_xtb} huckel={n_huckel} geom={n_geom}  "
                      f"elapsed={time.time()-t0:.0f}s", flush=True)
    print(f"ALL DONE xtb={n_xtb} (converged={n_conv}) huckel={n_huckel} "
          f"geom_only={n_geom} elapsed={time.time()-t0:.0f}s")


def pool_imap(tasks, n_workers):
    with Pool(n_workers, initializer=None) as pool:
        yield from pool.imap(worker, tasks, chunksize=2)


if __name__ == "__main__":
    main()
