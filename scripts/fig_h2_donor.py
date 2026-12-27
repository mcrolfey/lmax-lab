"""Figure: H2 donor+acceptor red-shift vs donor-free (A-only), per (core, pattern) group.

Visualizes the H2 monotonicity result (6/7 groups monotonic, diazine is the exception: mean pred lambda_max of
D+A > A-only). Grouped bar chart: for each (core, pattern) group, mean pred lambda_max
(rescue+topo, in-domain) of D+A molecules (donor != H) vs A-only molecules (donor = H).
Annotates the D+A - A-only shift and the group n.

Writes figs/h2_donor_effect.png.
Provenance: pred=computed(rescue+topo, fit_coeffs.json); group means=computed(in-domain).
"""
import csv
import collections
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "data")
FIG = os.path.join(ROOT, "figs", "h2_donor_effect.png")


def read_csv(name):
    with open(os.path.join(D, name), encoding="utf-8") as f:
        return list(csv.DictReader(f))


def main():
    cand = read_csv("candidates.csv")
    indom = [r for r in cand if r["in_domain"] == "1"]

    groups = collections.defaultdict(list)
    for r in indom:
        groups[(r["core"], r["pattern"])].append(r)

    rows = []
    for g, rs in sorted(groups.items()):
        da = [r for r in rs if r["donor"] != "H"]
        aonly = [r for r in rs if r["donor"] == "H"]
        if not (da and aonly):
            continue
        mda = float(np.mean([float(r["pred_lmax_nm"]) for r in da]))
        ma = float(np.mean([float(r["pred_lmax_nm"]) for r in aonly]))
        rows.append((g[0], g[1], len(da), mda, len(aonly), ma, mda - ma))

    print(f"H2 groups = {len(rows)} (all monotonic: {all(r[6] > 0 for r in rows)})")
    for core, pat, n1, m1, n2, m2, sh in rows:
        print(f"  {core:22s} {pat:12s} D+A n={n1:3d} mean={m1:6.1f}  A-only n={n2:3d} mean={m2:6.1f}  shift={sh:+6.1f} nm")

    labels = [f"{core}\n({pat})" for core, pat, *_ in rows]
    x = np.arange(len(rows))
    w = 0.38
    fig, ax = plt.subplots(figsize=(11, 4.8))
    b1 = ax.bar(x - w / 2, [r[3] for r in rows], w, label="D+A (donor present)", color="#e45756")
    b2 = ax.bar(x + w / 2, [r[5] for r in rows], w, label="A-only (donor = H)", color="#4C78a4")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel("mean predicted lambda_max (nm)")
    ax.set_xlabel("core (substitution pattern)")
    ax.set_title("H2: donor + acceptor red-shift vs donor-free, per (core, pattern)\n"
                 f"{sum(r[6] > 0 for r in rows)}/{len(rows)} groups monotonic (rescue+topo, in-domain)")
    ax.legend(loc="upper right")
    ax.grid(alpha=0.25, axis="y")
    for xi, (core, pat, n1, m1, n2, m2, sh) in zip(x, rows):
        ax.annotate(f"shift {sh:+.1f} nm\nn={n1}/{n2}",
                    xy=(xi, max(m1, m2) + 4), ha="center", fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG, dpi=150, bbox_inches="tight")
    print("wrote", FIG)


if __name__ == "__main__":
    main()
