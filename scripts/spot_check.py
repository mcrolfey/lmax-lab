"""Phase 2b: 5-molecule spot check — re-run xtb pipeline, |Δgap| < 0.01 eV."""
import csv, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import xtb_gaps as X

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GAP = os.path.join(ROOT, "data", "gap.csv")
SEED = 7

def main():
    rows = list(csv.DictReader(open(GAP)))
    rows = [r for r in rows if r["id"] != "id" and r["method"] == "xtb_gfn2"]
    random.seed(SEED)
    picks = random.sample(rows, 5)
    os.makedirs(os.path.join(ROOT, "data", "work"), exist_ok=True)
    worst = 0.0
    for r in picks:
        wd = os.path.join(ROOT, "data", "work", "SPOT_" + r["id"])
        res = X.worker((r, r["canonical_smiles"], wd))
        g0, g1 = float(r["gap_eV"]), float(res["gap_eV"])
        d = abs(g0 - g1)
        worst = max(worst, d)
        print(f"{r['id']} {r['canonical_smiles'][:40]:40s} orig={g0:.4f} rerun={g1:.4f} "
              f"|d|={d:.4f} {'PASS' if d < 0.01 else 'FAIL'} conv={res['converged']}")
    print(f"WORST |dgap| = {worst:.4f} eV  -> {'PASS (<0.01 eV)' if worst < 0.01 else 'FAIL'}")

if __name__ == "__main__":
    main()
