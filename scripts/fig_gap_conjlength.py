"""Figure: xtb GFN2 HOMO-LUMO gap vs conjugation length (library, by core) + cited anchors.

Supports H1 (conjugation length -> gap -> lambda_max): the KS gap shrinks as the largest
conjugated component grows, driving the red-shift. Library molecules (1002) are scattered
colored by CORE; the cited anchors are overlaid as black diamonds (provenance: they anchor
the gap->lmax calibration). Non-redundant with figs/lmax_vs_conjlength.png (anchors-only,
lambda_max) -- this is library-wide, gap units, core-colored, anchor-overlaid.

Writes figs/gap_vs_conjlength.png.
Provenance: gap=computed(xtb_gfn2); n_conj=RDKit(computed); anchors=cited.
"""
import csv
import json
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "data")
FIG = os.path.join(ROOT, "figs", "gap_vs_conjlength.png")

# key anchors to label (id -> short label)
LABEL = {
    "A01": "benzene", "A05": "pentacene", "A14": "azobenzene",
    "A18": "malononitrile", "A21": "Me2N-benzylidene-malononitrile",
}


def read_csv(name):
    with open(os.path.join(D, name), encoding="utf-8") as f:
        return list(csv.DictReader(f))


def main():
    lib = read_csv("library.csv")
    gaps = {r["id"]: r for r in read_csv("gap.csv")}
    adesc = read_csv("anchor_descriptors.csv")
    fc = json.load(open(os.path.join(D, "fit_coeffs.json"), encoding="utf-8"))
    topo = fc["rescue_Emax_gap_ncp_topo"]

    cores = sorted({r["core"] for r in lib})
    cmap = plt.cm.tab10

    fig, ax = plt.subplots(figsize=(9.5, 6.2))
    n_lib = 0
    for k, core in enumerate(cores):
        nc, gp = [], []
        for r in lib:
            if r["core"] != core:
                continue
            g = gaps.get(r["id"], {}).get("gap_eV")
            if not g:
                continue
            nc.append(int(r["n_conj_path"]))
            gp.append(float(g))
        ax.scatter(nc, gp, s=12, alpha=0.45, color=cmap(k % 10), label=core)
        n_lib += len(nc)

    # overlay the cited anchors (black diamonds) + label key ones
    for r in adesc:
        nc = int(r["n_conj_path"]); gp = float(r["gap_eV"])
        ax.scatter([nc], [gp], marker="D", s=70, color="black",
                   edgecolors="white", linewidths=0.6, zorder=5)
        if r["anchor_id"] in LABEL:
            ax.annotate(LABEL[r["anchor_id"]], (nc, gp),
                        textcoords="offset points", xytext=(8, 6), fontsize=8)

    ax.set_xlabel("n_conj_path (atoms in largest conjugated component)")
    ax.set_ylabel("xtb GFN2 HOMO-LUMO gap (eV)")
    ax.set_title(
        "xtb gap vs conjugation length (H1 mechanism)\n"
        f"library by core (n={n_lib}); cited anchors = black diamonds (n={len(adesc)})"
    )
    ax.legend(title="core", fontsize=8, loc="upper right", ncols=2)
    ax.grid(alpha=0.25)

    # text box: ranking model coefficients + H1 note
    txt = (
        f"Ranking model (rescue+topo, pi anchors; robust gate {'PASS' if topo['robust'] else 'FAIL'}):\n"
        f"Emax = {topo['a']:.4f}*gap + {topo['b']:.4f}*n_conj\n"
        f"        + {topo['d_topo']:.4f}*topo + {topo['intercept']:.4f}\n"
        f"Emax(eV) = 1239.84 / lambda_max(nm)\n"
        "H1: gap shrinks with conjugation length -> red-shift.\n"
        "Azo/nitrile anchors (low gap) sit OFF the pi trend (n-orbital decoupling)."
    )
    ax.text(0.01, 0.02, txt, transform=ax.transAxes, fontsize=8.5,
            va="bottom", bbox=dict(boxstyle="round", fc="white", alpha=0.85))

    fig.tight_layout()
    fig.savefig(FIG, dpi=150, bbox_inches="tight")
    print(f"gap_vs_conjlength.png written: library n={n_lib}, anchors n={len(adesc)}, cores={cores}")


if __name__ == "__main__":
    main()
