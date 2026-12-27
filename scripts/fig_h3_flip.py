"""Figure: H3 matched-pair para-vs-meta shift, rescue vs rescue+topo (the headline fix).

For every in-domain matched pair (same core/donor/acceptor/linker, one para-pattern and one
meta-pattern molecule), compute the predicted lambda_max shift para - meta under:
  - rescue model   Emax = a*gap + b*ncp + c                 (mean -18.0 nm, para higher 30/85)
  - rescue+topo    Emax = a*gap + b*ncp + d_topo*topo + int (mean +14.8 nm, para higher 64/85)
Two-panel figure: histogram of the 85 shifts, mean line + zero line, per panel.
Writes figs/h3_para_meta_flip.png.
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
FIG = os.path.join(ROOT, "figs", "h3_para_meta_flip.png")
PARA = ("para", "alpha,alpha", "para-like")


def read_csv(name):
    with open(os.path.join(D, name), encoding="utf-8") as f:
        return list(csv.DictReader(f))


def emax(gap, ncp, topo, fc, use_topo):
    e = fc["a"] * gap + fc["b"] * ncp
    if use_topo:
        e = e + fc["d_topo"] * topo + fc["intercept"]
    else:
        e = e + fc["c"]
    return e


def main():
    fc_all = json.load(open(os.path.join(D, "fit_coeffs.json"), encoding="utf-8"))
    resc = fc_all["rescue_Emax_gap_ncp"]
    topo = fc_all["rescue_Emax_gap_ncp_topo"]
    gaps = {r["id"]: r for r in read_csv("gap.csv")}
    lib = read_csv("library.csv")

    # matched pairs: (core, donor, acceptor, linker) -> {pattern: pred_lmax}
    pairs = {}
    for r in lib:
        if r["linker"] == "azo" or r["acceptor"] == "malononitrile":
            continue  # out-of-domain
        g = gaps.get(r["id"], {}).get("gap_eV")
        if not g:
            continue
        g = float(g); n = int(r["n_conj_path"])
        t = 1.0 if r["pattern"] in PARA else 0.0
        key = (r["core"], r["donor"], r["acceptor"], r["linker"])
        pairs.setdefault(key, {})[r["pattern"]] = (
            1239.84 / emax(g, n, t, resc, False),
            1239.84 / emax(g, n, t, topo, True),
        )

    shifts_resc, shifts_topo = [], []
    for key, v in pairs.items():
        if "para" in v and "meta" in v:
            shifts_resc.append(v["para"][0] - v["meta"][0])
            shifts_topo.append(v["para"][1] - v["meta"][1])

    sr, st = np.array(shifts_resc), np.array(shifts_topo)
    print(f"matched pairs = {len(sr)}; rescue mean = {sr.mean():+.1f} nm (para>0 in {int((sr>0).sum())}); "
          f"rescue+topo mean = {st.mean():+.1f} nm (para>0 in {int((st>0).sum())})")

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), sharex=True)
    bins = np.arange(-60, 90, 7.5)
    for ax, sh, lab, mean in [
        (axes[0], sr, "rescue (gap + n_conj)", sr.mean()),
        (axes[1], st, "rescue + topology", st.mean()),
    ]:
        ax.hist(sh, bins=bins, color="#4C78a4" if mean < 0 else "#e45756", edgecolor="white")
        ax.axvline(0, color="k", lw=1, ls="--")
        ax.axvline(mean, color="#f58518", lw=2)
        ax.set_title(f"{lab}\nmean para-meta = {mean:+.1f} nm")
        ax.set_xlabel("matched-pair shift (para - meta), nm")
        ax.set_ylabel("count")
    axes[0].set_ylabel("count")
    fig.suptitle(f"H3: the ordering depends on the topology term (t = {topo['t_topo']:.2f}, not significant)", y=1.02)
    fig.tight_layout()
    fig.savefig(FIG, dpi=150, bbox_inches="tight")
    print("wrote", FIG)


if __name__ == "__main__":
    main()