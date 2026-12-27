"""Unit tests + data-integrity checks for the lmax-lab pipeline (pytest).

Covers the pure functions that carry the most risk of silent breakage:
  conj_path_size / conj_component  (conjugated-graph component)
  huckel_gap                       (fallback A, beta = -2.8 eV)
  parse_orbitals                   (xtb stdout parsing, LAST-occurrence rule)
  rescue_pred / bm_scaffold        (operative ranking model + scaffold key)
  split-hash reproducibility       (models.py sha256, stable SMILES not Mol repr)
Plus data-integrity assertions across every committed CSV/JSON artifact
(row counts, converged flags, NaN policy, provenance, unit consistency).

Run from repo root:  python -m pytest tests\\test_pipeline.py -v
"""
import csv
import hashlib
import json
import os
import sys

import numpy as np
import pytest
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from scripts.enumerate_library import CORES, conj_path_size
from scripts.bench_handoff import stock_mass_mg
from scripts.xtb_gaps import conj_component, huckel_gap, parse_orbitals
from scripts.candidates import rescue_pred, bm_scaffold

D = os.path.join(ROOT, "data")


def read_csv(name):
    with open(os.path.join(D, name), encoding="utf-8") as f:
        return list(csv.DictReader(f))


# ---------------------------------------------------------------- pure functions

def test_conj_path_size():
    assert conj_path_size(Chem.MolFromSmiles("c1ccccc1")) == 6      # benzene
    assert conj_path_size(Chem.MolFromSmiles("c1ccc(-c2ccccc2)cc1")) == 12  # biphenyl (biaryl sp2-sp2 single bond conjugates)
    assert conj_path_size(Chem.MolFromSmiles("Cc1ccccc1")) == 6     # toluene (sp3 methyl excluded)
    assert conj_path_size(Chem.MolFromSmiles("C=CC=C")) == 4        # butadiene
    assert conj_path_size(Chem.MolFromSmiles("c1ccc2ccccc2c1")) == 10  # naphthalene
    assert conj_path_size(Chem.MolFromSmiles("CC")) == 1            # ethane: no pi bond -> component = 1 atom


def test_conj_component():
    adj, best = conj_component(Chem.MolFromSmiles("c1ccccc1"))
    assert len(best) == 6
    assert adj[0]  # adjacency populated


def test_huckel_gap_pure_carbon():
    # Hückel with beta = -2.8 eV; pure-carbon pi systems have analytic gaps.
    ethylene, ne = huckel_gap(Chem.MolFromSmiles("C=C"))
    assert ethylene == pytest.approx(2 * 2.8, abs=1e-3)   # 5.6 eV
    benzene, ne = huckel_gap(Chem.MolFromSmiles("c1ccccc1"))
    assert benzene == pytest.approx(2 * 2.8, abs=1e-3)    # 5.6 eV
    butadiene, ne = huckel_gap(Chem.MolFromSmiles("C=CC=C"))
    assert butadiene == pytest.approx(2 * 0.618034 * 2.8, abs=1e-2)  # 3.4608 eV


def test_parse_orbitals():
    stdout = """
    some header line
    -3.21111 (HOMO)
    -1.24500 (LUMO)
    HOMO-LUMO GAP  1.96611 eV
    """
    homo, lumo, gap = parse_orbitals(stdout)
    assert homo == pytest.approx(-3.21111)
    assert lumo == pytest.approx(-1.24500)
    assert gap == pytest.approx(1.96611)


def test_parse_orbitals_last_occurrence():
    # Final SCF (after optimization) = LAST occurrence of each marker.
    stdout = """
    -3.00000 (HOMO)
    -2.90000 (HOMO)
    -1.10000 (LUMO)
    -1.24500 (LUMO)
    """
    homo, lumo, gap = parse_orbitals(stdout)
    assert homo == pytest.approx(-2.90000)
    assert lumo == pytest.approx(-1.24500)
    assert gap is None


def test_rescue_pred_known_coefficients():
    fc = {
        "a": 0.45664860999454115, "b": -0.03615089494478474,
        "d_topo": -0.22833787364648858, "intercept": 2.8615366978771952,
    }
    lmax, emax = rescue_pred(2.0, 10, 1, fc)
    assert emax == pytest.approx(3.184987, abs=1e-4)
    assert lmax == pytest.approx(389.1, abs=0.5)
    # topo=0 (meta / no through-conjugation) -> higher Emax -> bluer; para (topo=1) red-shifts
    lmax0, emax0 = rescue_pred(2.0, 10, 0, fc)
    assert emax0 == pytest.approx(3.413325, abs=1e-4)
    assert lmax > lmax0  # para red-shifts vs meta (d_topo < 0 -> topo=1 lowers Emax)


def test_bm_scaffold():
    assert bm_scaffold("Cc1ccccc1") == "c1ccccc1"          # alkyl chain removed
    assert bm_scaffold("NCCc1ccccc1") == "c1ccccc1"        # chain removed
    assert bm_scaffold("c1ccc(-c2ccccc2)cc1") == "c1ccc(-c2ccccc2)cc1"
    assert isinstance(bm_scaffold("c1ccccc1"), str)        # SMILES string, NOT Mol repr


def test_stock_mass():
    # 1.0 mM in 10 mL = 0.01 mmol -> 3.384 mg at 338.4 g/mol
    assert stock_mass_mg(338.4) == pytest.approx(3.384)


# ---------------------------------------------------------------- split hash

def test_split_hash_reproducible():
    rows = read_csv("anchor_descriptors.csv")
    scaff = [bm_scaffold(r["smiles"]) for r in rows]
    h = hashlib.sha256(
        "\n".join(sorted(f"{r['anchor_id']}|{s}" for r, s in zip(rows, scaff))).encode()
    ).hexdigest()
    assert h == "c4d4fdfd3918791c2296a97e75d75428369242211978dbc2815c515462d76e1c"
    assert len(set(scaff)) == 7


# ---------------------------------------------------------------- data integrity

def test_library_integrity():
    lib = read_csv("library.csv")
    assert len(lib) == 1002
    assert len({r["canonical_smiles"] for r in lib}) == 1002   # deduplicated
    assert all(r["canonical_smiles"] for r in lib)


def test_phnh_donor_is_n_linked():
    # Ph-NH-X anilino: secondary N attached to phenyl and to the linker/core, never a free NH2
    anilino = Chem.MolFromSmarts("[cH]1[cH][cH][cH][cH]c1[NX3;H1]")
    nh2 = Chem.MolFromSmarts("[NX3;H2]")
    rows = [r for r in read_csv("library.csv") if r["donor"] == "PhNH"]
    assert len(rows) == 168
    for r in rows:
        mol = Chem.MolFromSmiles(r["canonical_smiles"])
        assert mol.HasSubstructMatch(anilino), r["id"]
        assert not mol.HasSubstructMatch(nh2), r["id"]


def test_diazine_core_is_pyrimidine():
    pyrimidine = Chem.MolFromSmarts("c1cncnc1")
    core = Chem.MolFromSmiles(CORES["diazine"][0].format(D="", L="", A="C"))
    assert core.HasSubstructMatch(pyrimidine)
    prec = [r for r in read_csv("precursors.csv") if r["name"].startswith("diazine-")]
    assert prec and all(Chem.MolFromSmiles(r["smiles"]).HasSubstructMatch(pyrimidine) for r in prec)


def test_gap_integrity():
    g = read_csv("gap.csv")
    assert len(g) == 1002
    assert all(r["method"] == "xtb_gfn2" for r in g)            # 0 fallbacks
    assert all(r["converged"] == "True" for r in g)             # 100% converged
    assert all(r["gap_eV"] for r in g)


def test_ct_integrity():
    ct = read_csv("ct.csv")
    assert len(ct) == 1002


def test_descriptors_nan_policy():
    d = read_csv("descriptors.csv")
    assert len(d) == 1002
    # documented NaN policy: 3 empty backbone_dihedral_rmsd (H-donor + CF3, no backbone bond)
    assert sum(1 for r in d if r["backbone_dihedral_rmsd"] == "") == 3
    assert "provenance" in d[0]


def test_anchors_integrity():
    a = read_csv("anchors.csv")
    assert len(a) == 13
    assert len({r["class"] for r in a}) == 5
    assert all(r["solvent_method"] and r["source"] for r in a)
    lmax = [float(r["lmax_nm"]) for r in a]
    assert min(lmax) == 203.5 and max(lmax) == 578.0
    # Emax = 1239.84 / lmax consistency (anchor column present)
    for r in a:
        if r.get("Emax_eV"):
            assert abs(1239.84 / float(r["lmax_nm"]) - float(r["Emax_eV"])) < 0.01


def test_anchor_structures_match_names():
    # Independent of the SMILES table: formula, plus inner thiophenes linked at 2,5 (alpha,alpha')
    formula = {"Benzene": "C6H6", "Naphthalene": "C10H8", "Anthracene": "C14H10", "Tetracene": "C18H12", "Pentacene": "C22H14",
               "2,2'-Bithiophene": "C8H6S2", "alpha-Terthiophene": "C12H8S3", "alpha-Quaterthiophene": "C16H10S4",
               "alpha-Sexithiophene": "C24H14S6", "4-Nitroaniline": "C6H6N2O2", "3-Nitroaniline": "C6H6N2O2",
               "4-Nitrophenol": "C6H5NO3", "N,N-Dimethyl-4-nitroaniline": "C8H10N2O2", "Azobenzene": "C12H10N2",
               "4-Aminoazobenzene": "C12H11N3", "4-Dimethylaminoazobenzene (butter yellow)": "C14H15N3",
               "Methyl red": "C15H15N3O2", "Malononitrile": "C3H2N2", "Benzylidenemalononitrile": "C10H6N2",
               "4-Nitrobenzylidenemalononitrile": "C10H5N3O2", "4-(Dimethylamino)benzylidenemalononitrile": "C12H11N3"}
    inner = {"2,2'-Bithiophene": 0, "alpha-Terthiophene": 1, "alpha-Quaterthiophene": 2, "alpha-Sexithiophene": 4}
    linked = Chem.MolFromSmarts("c1(-c)sc(-c)cc1")
    a = read_csv("anchors.csv")
    assert {r["name"] for r in a} <= set(formula)
    for r in a:
        mol = Chem.MolFromSmiles(r["smiles"])
        assert Chem.rdMolDescriptors.CalcMolFormula(mol) == formula[r["name"]], r["name"]
        if r["name"] in inner:
            assert len(mol.GetSubstructMatches(linked)) == inner[r["name"]], r["name"]


def test_candidates_integrity():
    c = read_csv("candidates.csv")
    assert len(c) == 1002
    assert sum(1 for r in c if r["in_domain"] == "1") == 625
    assert "topo" in c[0]
    # topo counts must match pattern counts: para 576 + alpha,alpha 144 + para-like 144 = 864
    assert sum(1 for r in c if r["topo"] == "1") == 864
    assert sum(1 for r in c if r["topo"] == "0") == 138
    assert "provenance" in c[0]


def test_measurements_template_integrity():
    m = read_csv("measurements_template.csv")
    assert len(m) == 625
    assert all(r["measured_lmax_nm"] == "" for r in m)          # blank for bench
    assert all(r["solvent"] == "EtOH" for r in m)


def test_precursors_integrity():
    p = read_csv("precursors.csv")
    assert len(p) == 146


def test_fit_coeffs_integrity():
    fc = json.load(open(os.path.join(D, "fit_coeffs.json"), encoding="utf-8"))
    assert "rescue_Emax_gap_ncp" in fc and "rescue_Emax_gap_ncp_topo" in fc
    for k in ("rescue_Emax_gap_ncp", "rescue_Emax_gap_ncp_topo"):
        assert fc[k]["gate"] is (fc[k]["loso_scaff_r2"] >= 0.85)
    # a failing model must be announced wherever its ranking is published
    if not fc["rescue_Emax_gap_ncp_topo"]["robust"]:
        assert "NOT READY FOR THE BENCH" in open(os.path.join(D, "bench_handoff.md"), encoding="utf-8").read()
        assert "does not pass validation robustly" in open(os.path.join(D, "candidates_summary.md"), encoding="utf-8").read()
    for k in ("rescue_Emax_gap_ncp", "rescue_Emax_gap_ncp_topo"):  # robust = passes without any one anchor
        assert fc[k]["robust"] is (fc[k]["gate"] and fc[k]["jackknife_min_r2"] >= 0.85)


def test_rescue_topo_reproduces_candidates():
    # End-to-end: fit_coeffs rescue_Emax_gap_ncp_topo must reproduce candidates.csv pred_emax_eV.
    fc = json.load(open(os.path.join(D, "fit_coeffs.json"), encoding="utf-8"))["rescue_Emax_gap_ncp_topo"]
    c = read_csv("candidates.csv")
    worst = 0.0
    for r in c:
        if r["in_domain"] != "1":
            continue
        emax = (fc["a"] * float(r["gap_eV"]) + fc["b"] * float(r["n_conj_path"])
                + fc["d_topo"] * int(r["topo"]) + fc["intercept"])
        worst = max(worst, abs(emax - float(r["pred_emax_eV"])))
    assert worst < 0.001
