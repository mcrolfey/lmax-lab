"""Phase 2c: CT index via xtb --molden (HOMO/LUMO heavy-atom density centroids).
Re-runs the full library with --molden (parallel), parses molden.input,
writes data/ct.csv: id, ct_dist_A, homo_centroid_A, lumo_centroid_A, n_funcs.

Notes (documented approximations):
- xtb 6.8.0 molden writer emits heavy atoms only (H excluded) -> centroids are
  heavy-atom density centroids; H density is ~spherically symmetric on C anyway.
- CT index = |centroid(HOMO density) - centroid(LUMO density)| in Angstrom,
  density weight = sum of squared MO coefficients per atom (atom-localized).
"""
import csv, os, re, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import xtb_gaps as X
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LIB = os.path.join(ROOT, "data", "library.csv")
CT = os.path.join(ROOT, "data", "ct.csv")
WORK = os.path.join(ROOT, "data", "work_molden")
NUML = {"s": 1, "p": 3, "d": 6, "f": 10}
BOHR_A = 0.5291772109

FIELDNAMES = ["id", "ct_dist_A", "homo_centroid_A", "lumo_centroid_A", "n_funcs", "n_atoms_total", "converged"]


def parse_molden(path):
    lines = open(path, encoding="utf-8", errors="replace").read().splitlines()
    # atoms (Bohr): element, idx, Z, x, y, z
    atoms = {}
    i = next(k for k, l in enumerate(lines) if l.strip() == "[Atoms] AU")
    for l in lines[i + 1:]:
        if l.startswith("[") or not l.strip():
            break
        p = l.split()
        if len(p) >= 6:
            atoms[int(p[1])] = (p[0], float(p[3]), float(p[4]), float(p[5]))
    # GTO: functions per atom
    funcs = {}
    j = next(k for k, l in enumerate(lines) if l.strip() == "[GTO]")
    cur = None
    for l in lines[j + 1:]:
        s = l.strip()
        if s.startswith("["):
            break
        m = re.match(r"^(\d+)\s+(\d+)$", s)
        if m:
            cur = int(m.group(1)); funcs[cur] = 0; continue
        m = re.match(r"^([spd])\s+(\d+)\s+([\d.]+)$", s)
        if m and cur is not None:
            funcs[cur] += NUML[m.group(1)]
    # MO blocks
    blocks = []
    k = next((k for k, l in enumerate(lines) if l.strip() == "[MO]"), None)
    if k is None:
        k = next((k for k, l in enumerate(lines) if l.startswith("Sym=")), len(lines))
    cur = None
    for l in lines[k:]:
        if l.startswith("Sym="):
            cur = {"ene": None, "occ": None, "coef": []}
            blocks.append(cur); continue
        if l.startswith("Ene="):
            cur["ene"] = float(l.split("=")[1]); continue
        if l.startswith("Occup="):
            cur["occ"] = float(l.split("=")[1]); continue
        m = re.match(r"^\s+(\d+)\s+([-+.\dEe]+)\s*$", l)
        if m and cur is not None:
            cur["coef"].append((int(m.group(1)), float(m.group(2))))
    # map function index -> atom via cumulative function counts
    atom_of = {}
    n = 0
    for a in sorted(funcs):
        for _ in range(funcs[a]):
            n += 1; atom_of[n] = a
    def centroid(block):
        w = {}
        for fi, c in block["coef"]:
            a = atom_of.get(fi)
            if a is None:
                continue
            w[a] = w.get(a, 0.0) + c * c
        tw = sum(w.values())
        if tw <= 0:
            return None
        cx = sum(w[a] * atoms[a][1] for a in w) / tw
        cy = sum(w[a] * atoms[a][2] for a in w) / tw
        cz = sum(w[a] * atoms[a][3] for a in w) / tw
        return (cx, cy, cz)
    occ = [b for b in blocks if b["ene"] is not None and b["occ"] is not None]
    occ.sort(key=lambda b: b["ene"])
    homo = next((b for b in reversed(occ) if b["occ"] > 0), None)
    lumo = next((b for b in occ if b["occ"] == 0), None)
    if homo is None or lumo is None:
        return None
    ch, cl = centroid(homo), centroid(lumo)
    if ch is None or cl is None:
        return None
    d = ((ch[0] - cl[0]) ** 2 + (ch[1] - cl[1]) ** 2 + (ch[2] - cl[2]) ** 2) ** 0.5
    return {"ct_dist_A": round(d * BOHR_A, 4),
            "homo_centroid_A": f"{ch[0]:.3f},{ch[1]:.3f},{ch[2]:.3f}",
            "lumo_centroid_A": f"{cl[0]:.3f},{cl[1]:.3f},{cl[2]:.3f}",
            "n_funcs": sum(funcs.values()), "n_atoms_total": len(atoms)}


def worker(row, smiles, wd):
    mh, notes = X.embed_and_opt(smiles, wd)
    if mh is None:
        return {"id": row["id"], "ct_dist_A": "", "converged": False, "notes": notes}
    os.makedirs(wd, exist_ok=True)
    in_xyz = os.path.join(wd, "in.xyz")
    X.write_xyz(mh, in_xyz)
    p = subprocess.run([X.XTB, "in.xyz", "--gfn2", "--opt", "--molden"], cwd=wd,
                       capture_output=True, text=True, encoding="utf-8",
                       errors="replace", timeout=600)
    conv = os.path.exists(os.path.join(wd, ".xtboptok")) and p.returncode == 0
    mp = os.path.join(wd, "molden.input")
    if conv and os.path.exists(mp):
        try:
            r = parse_molden(mp)
            if r:
                r["id"] = row["id"]; r["converged"] = True
                return r
        except Exception as e:
            notes = f"molden parse err: {e}"
    return {"id": row["id"], "ct_dist_A": "", "converged": conv, "notes": notes}


def main():
    rows = [r for r in csv.DictReader(open(LIB)) if r["id"] != "id"]
    done = {}
    if os.path.exists(CT):
        done = {r["id"]: r for r in csv.DictReader(open(CT)) if r["ct_dist_A"] != ""}
    todo = [r for r in rows if r["id"] not in done]
    os.makedirs(WORK, exist_ok=True)
    t0 = time.time()
    out = open(CT, "a", newline="") if os.path.exists(CT) else open(CT, "w", newline="")
    w = csv.DictWriter(out, fieldnames=FIELDNAMES)
    if not os.path.exists(CT) or os.path.getsize(CT) == 0:
        w.writeheader()
    n = 0; nok = 0
    with ThreadPoolExecutor(max_workers=14) as ex:
        futs = []
        for r in todo:
            wd = os.path.join(WORK, r["id"])
            futs.append(ex.submit(worker, r, r["canonical_smiles"], wd))
        for f in futs:
            res = f.result()
            n += 1
            if res["ct_dist_A"] != "":
                nok += 1
                w.writerow({k: res.get(k, "") for k in FIELDNAMES})
            else:
                print(f"!! {res['id']} CT fail: {res.get('notes','')}")
            if n % 50 == 0:
                out.flush()
                print(f"{n}/{len(todo)} CT ok={nok} elapsed={time.time()-t0:.0f}s")
    out.close()
    print(f"CT DONE ok={nok}/{n} elapsed={time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()