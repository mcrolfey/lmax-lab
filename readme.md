# lmax-lab — Conjugated Donor–π–Acceptor λ_max Prediction

Computational experiment: build a ~1000-molecule conjugated donor–π–acceptor (D–π–A) library,
compute HOMO/LUMO gaps (GFN2-xTB), calibrate gap → λ_max on cited experimental anchors, fit and
compare models, rank candidates, adversarially verify, and hand off a bench-measurement package.

**Hypotheses (verdicts below):**
- **H1** — λ_max increases with conjugation length, planarity, donor/acceptor strength.
- **H2** — donor + acceptor together red-shift more than either alone.
- **H3** — para substitution conjugates through the bridge; meta does not.

Units: eV / nm. Conversion used everywhere: `Emax(eV) = 1239.84 / λ_max(nm)`.
Provenance discipline: every number is **computed | anchor (cited) | assumed | estimated**;
CSVs carry a `provenance` column; nothing invented (NaN where unknown).

---

> **Status (2026-12-27): the calibration is not validated (it passes its gate only narrowly, and not robustly), so do not use the candidate ranking or the bench handoff.**
> See §5.

## 1. Library (data/library.csv)

1002 molecules = 6 cores × 6 donors × 6 acceptors × 4 linkers, canonical SMILES, deduplicated
(0 invalid, 6 duplicates removed: H-donor + direct-linker para ≡ meta), `n_conj_path ≥ 4`.

| axis | values | counts |
|---|---|---|
| cores | benzene, biphenyl, thiophene, phenylene_vinylene, phenylene_ethynylene, diazine | 282 / 144 / 144 / 144 / 144 / 144 |
| donors | H, MeO, NH2, NMe2, NEt2, PhNH | 162 / 168 ×5 |
| acceptors | NO2, CN, CHO, COOMe, malononitrile, CF3 | 167 ×6 |
| linkers | direct, vinylene, ethynylene, azo | 246 / 252 / 252 / 252 |
| patterns | para, meta, alpha,alpha, para-like | 576 / 138 / 144 / 144 |

30 distinct Bemis–Murcko scaffolds. Malononitrile acceptor is the arylidene form
`C=C(C#N)C#N` (quinoid methide fails kekulization on benzene-family rings — logged);
the `-CH=C(CN)2` linker was dropped (valence-5 impossible).

## 2. Gap computation (data/gap.csv, data/geom/)

- **Primary:** GFN2-xTB v6.8.0 (`bin\xtb.exe`, Windows binary from GitHub releases; pip `xtb`
  failed — no Fortran toolchain, logged). RDKit ETKDGv3 (seed 42) + MMFF → xyz → `xtb --gfn2 --opt`.
- **Result: 1002/1002 xtb_gfn2, converged = 100%** (gate ≥ 90% ✓), **0 fallbacks**.
- Gap range 0.43–4.69 eV (median 1.95 eV). Hückel fallback (β = −2.8 eV, Streitwieser params)
  and RDKit/MMFF geometry fallback documented but unused.
- **Spot check** (5 molecules, seed 7, fresh rerun): worst |Δgap| = 0.0000 eV → PASS (< 0.01 eV).
- BLA (bond-length alternation) computed from the largest conjugated component; triple bonds excluded.

## 3. CT index (data/ct.csv)

HOMO/LUMO heavy-atom density centroids from `xtb --molden` (xtb 6.8.0 molden writer omits H —
documented approximation). 1002/1002 parsed; ct range 0.118–12.66 Å (median 3.90 Å).
Benzene sanity check: CT = 0.0003 Å (ring center ✓).

## 4. Anchors (data/anchors.csv, data/anchor_descriptors.csv)

**13 cited experimental λ_max**, chosen by a rule committed before the refit (`data/anchor_rule.md`): the longest-wavelength peak with
ε ≥ 1000, solvent named, from a source that was actually read. λ range 203.5–578 nm. This is below the original target of 20.

Classes: oligoacene (5), oligothiophene (1), nitroaniline (3), nitrophenol (1), aminoazobenzene (3).

Eight earlier anchors were dropped: bithiophene, quaterthiophene, sexithiophene and methyl red (no solvent named); malononitrile
(its only band is far too weak); and the three benzylidenemalononitriles (no source that could be read). Reasons are in
`scripts/build_anchors.py`; the check of the old values is in `data/anchor_wavelength_check.md`.

Weakest entry: benzene's 203.5 nm is the base value of a handbook table, not a measured spectrum that was inspected.

## 5. Calibration (data/calibration.md, data/fit_coeffs.json)

**The model scores just above the gate (scaffold-LOSO R² ≥ 0.85), but the pass is not robust, so it is not treated as validated.**

| model | anchors | in-sample R² | scaffold-LOSO R² | worst with one anchor removed | class-LOSO R² | MAE (nm) | verdict |
|---|---|---|---|---|---|---|---|
| λ_max = a·gap + b | all 13 | 0.446 | −0.301 | – | −0.602 | 45.9 | **FAIL** |
| Emax = a·gap + b·n_conj + c ("rescue") | 10 π | 0.973 | 0.855 | 0.522 | 0.716 | 14.9 | passes, **not robust** |
| rescue + topology term | 10 π | 0.986 | 0.862 | 0.528 | 0.876 | 10.1 | passes, **not robust** |

R² for the two 10-anchor models is in Emax space; MAE is in-sample. In nm the rescue model's held-out R² is 0.825 and its MAE 32.2 nm.

Why the pass is not trusted:
- Removing pentacene, benzene, anthracene or tetracene drops the rescue score below 0.85 (0.52, 0.61, 0.71, 0.75).
- Three or four coefficients are fitted to 10 molecules, and five of those are one family (acenes).
- The rule was written after trial scores had been seen (0.21 to 0.92 depending on benzene), so this was not a blind test.

The topology term (`topo` = 1 for para-type patterns) improves the scores slightly but is not significant (t = −2.29; 2.45 needed at df = 6).

**History (2026-12-27).** The first version reported a pass (R² 0.877 / 0.882). Five anchor structures were wrong; correcting them
gave 0.624 / 0.572. Several wavelengths were then found to be wrong or to refer to weak bands; applying the rule gives the table above.

## 6. Models (data/model_report.md, data/model_predictions.csv, figs/)

Split: leave-one-BM-scaffold-out (never random). Split hash
`c4d4fdfd3918791c2296a97e75d75428369242211978dbc2815c515462d76e1c` (7 unique scaffolds / 13 anchors).

| model | in R² | LOSO R² | LOSO MAE (nm) |
|---|---|---|---|
| HGB (13 descriptors) | 0.965 | −0.774 | 102.3 |
| QR_median (quantile, α=0.01) | 0.999 | 0.639 | 38.2 |
| B1_conj (conjugation length alone) | 0.745 | 0.323 | 59.9 |
| B2_hammett (Hammett σ_p sum alone) | 0.046 | −0.312 | 73.3 |
| B3_gap (HOMO–LUMO gap alone) | 0.446 | −0.301 | 72.2 |
| rescue_reference (10 π anchors, nm space) | −2.534 | 0.825 | 32.2 |

The rescue row's in-sample column covers all 13 anchors, including the azo dyes it was not fitted to; its LOSO columns cover the 10 π
anchors only, so they are not directly comparable with the others. 13 anchors are too few for 13 descriptors.

## 7. Candidates (data/candidates.csv, data/candidates_summary.md, data/precursors.csv)

Ranking = rescue+topo model (`pred_lmax_nm = 1239.84 / Emax_pred`, §5; **not validated, illustrative only**),
in-domain = 625 molecules (azo-linker + malononitrile excluded). `topo` column records the
per-molecule through-conjugation flag. Flags (assumed thresholds, documented):
- `sa_score`: rdkit Contrib SAScore (1 best–10 worst); library range 1.09–3.90.
- `air_sensitive`: donor ∈ {NH2, NMe2, NEt2, PhNH} → 672 molecules.
- `low_solubility`: Crippen logP > 4.5 OR MW > 350 → 145 molecules.

- **Extrapolation:** 15 of the top 25 have a smaller xtb gap than any π anchor (1.23 eV), so the top of the ranking is outside the
  calibrated range. The top prediction moved from 544 to 773 nm when the anchors were corrected.
- **Top-25** (in-domain, by pred λ_max): 11 distinct scaffolds → gate ≥ 8 **PASS** (diversity only; says nothing about accuracy).
- **Butina-25** (ECFP4 r=2, 1024-bit; Tanimoto similarity cutoff 0.6 = distance 0.4;
  rdkit 2026.9.3 dropped `ButinaCluster` → `ClusterData` on distance matrix): 226 clusters,
  25 representatives, 14 scaffolds.
- **H2 monotonicity: 6/7 (core, pattern) groups monotonic** (mean pred λ_max of D+A > A-only;
  diazine/para-like is the exception at −20.7 nm).
  Invariant under topology promotion (topo depends only on pattern, so same-group shifts
  cancel). Library limitation: no H-acceptor → true donor-only reference impossible (documented).
- **Precursors: 146 rows** (~150 target): cores/donors/acceptors/linkers × 5 variants +
  16 reagents + 20 auxiliaries.

## 8. Bench handoff (data/bench_handoff.md, data/measurements_template.csv)

**Not ready for the bench: the ranking model is not validated (§5).** Kept to show the format. Current top 5
(L0789 773.2 nm, L0836 700.3, L0668 692.6, L0788 684.9, L0811 679.4), each with an exact UV-Vis/EtOH recipe
(MW/100 mg in 10 mL → 1.0 mM stock, diluted 1:100 to 10 µM, 1 cm quartz, 200–800 nm, 3 replicates), 4 controls (C1 donor-free analog,
C2 4-nitroaniline 375 nm standard, C3 EtOH blank, C4 same-sample repeat), and a falsifier:
**model falsified if measured λ_max < pred − 20 nm (2 × in-sample MAE; likely too strict, since the held-out error is larger) OR the
D+A red-shift vs the donor-free control ≤ 0 nm.** `measurements_template.csv`: 625
in-domain rows, `measured_*` blank, fixed columns.

**Falsifier dry-run** (`scripts/falsifier_dryrun.py` → `data/falsifier_dryrun_report.md`):
synthetic measurements (3 replicates, pred + N(0, 2 nm), seed 7) pushed through the falsifier
logic end-to-end. Injected bad cases detected 10/10 (F1: measured = pred−26 nm; F2: no donor
red-shift). Clean baseline: F1 false-positives **0/625**; F2 fires **111/600** — decomposed
honestly: donor==H reference molecules have zero donor red-shift by construction (~50% fire from
noise) and diazine/para-like amine donors *invert* the modelled red-shift (amine raises the xtb
gap), so F2 is a **secondary** falsifier (F1 primary). This caveat is carried into the bench
handoff falsifier text.

## 9. Verification audit (data/verification_report.md)

Each check uses a **different oracle** from the one that produced the number:

| check | oracle | verdict |
|---|---|---|
| (a) Hückel-vs-xtb gap correlation | independent Hückel (β = −2.8 eV) | **FAIL** (honest): Pearson r = 0.452, Spearman 0.453 — Hückel captures the conjugation trend only partially |
| (b) perturbed-geometry xtb rerun | different ETKDG seed (100) + random coords | **FAIL** (honest): max |Δgap| = 0.533 eV, but 6/6 converged → conformer-space sensitivity (backbone torsion), not convergence failure; same-seed reruns give 0.0000 eV (xtb deterministic) |
| (c) Emax = 1239.84/λ consistency | arithmetic re-derivation | **PASS** (max |Δ| = 0.0000 eV) |
| (d) scaffold-split disjointness + hash | recomputed BM scaffolds + sha256 | **PASS** (7 groups disjoint; hash matches) |
| (e) rescue refit LOSO | fresh OLS lstsq (no coefficient reuse) | **PASS** (0.855 = saved): reproducible, but see §5 on robustness |
| (f) report ↔ predictions | recompute from model_predictions.csv | **PASS** (all 6 models within 0.01 R² / 0.5 nm MAE) |

## 10. Hypothesis verdicts

- **H1 WEAKLY SUPPORTED.** Longer conjugation goes with longer λ_max across the anchors (+18.4 nm per atom, in-sample R² 0.745),
  but it predicts held-out scaffolds poorly (LOSO R² = 0.323). `figs/gap_vs_conjlength.png` shows the gap trend.
- **H2 NOT ESTABLISHED.** Predicted λ_max is longer with a donor in 6/7 (core, pattern) groups (+63.2 to +120.9 nm; diazine −20.7 nm,
  `figs/h2_donor_effect.png`). These are predictions from a model that is not validated, and the library has no donor-only reference.
- **H3 NOT SUPPORTED.** Without the topology term, para is predicted *below* meta (mean −18.0 nm, para higher in 30/85 pairs). Adding
  the term flips that (+14.8 nm, 64/85; `figs/h3_para_meta_flip.png`), but the term is not significant, so the flip is put in by hand.
  The one measured pair shows no difference: 4- and 3-nitroaniline absorb at 375 and 374 nm in alcohol. (An earlier version of this
  readme said that pair supported H3, using 380 vs 365 nm; that was wrong.)

## 11. Known limitations (data/descriptor_rationale.md)

- CT index is a heavy-atom-density-centroid approximation (xtb 6.8.0 molden omits H).
- 3 NaN backbone_rmsd (H-donor + CF3, no backbone bond — physically correct).
- ortho_flag all-0 (library has no ortho patterns); single-group Hammett σ sums; constant
  solvent π* (0.60, zero variance → dropped from models).
- Rescue calibration uses 10/13 anchors (subset selection flagged); azo/nitrile members are
  out-of-domain extrapolations. The out-of-domain stress test (`scripts/ood_calibration.py`
  -> `data/ood_calibration_report.md`) confirms the boundary: applying the rescue+topo model
  to the 3 azo anchors gives MAE = **335.5 nm** (catastrophic — N=N lone pairs decouple the pi KS gap from the pi-pi* band).
  No nitrile anchor has a usable source, so that class is untested. Recommendation: keep OOD members `in_domain=0`.
- Only 10 π anchors; more sourced molecules are needed before any pass can be trusted. Solvents differ between anchors.
- Hückel fallback agreement with xtb is weak (r = 0.45).
- Falsifier F2 (D+A red-shift vs donor-free control) is a **secondary** falsifier: the dry-run
  (`data/falsifier_dryrun_report.md`) shows it false-fires on donor==H reference molecules (zero
  donor red-shift by construction) and on diazine/para-like where the amine donor raises the xtb
  gap, inverting the modelled red-shift. F1 (pred margin, 0 false positives) is primary.
- 25 in-domain molecules (all benzene/meta/direct-linker) have no H-donor analog: the
  H-donor + direct-linker para≡meta dedup collapsed their acceptor-benzene reference under a
  different pattern label, so they are excluded from the F2 control comparison (25/625).

## 12. Reproduce

Run from the repo root. Requires `bin\xtb.exe` (v6.8.0), rdkit 2026.9.3, sklearn 1.10.0,
pytest 9.2.0, numpy/scipy/matplotlib (dep floors pinned in `requirements.txt`). (Windows:
PowerShell `;` not `&&`; UTF-8 file writes.) A GitHub Actions CI gate (`.github/workflows/ci.yml`)
runs the 22 tests on push (installs from `requirements.txt`).

```
python scripts\enumerate_library.py    # data/library.csv (1002 rows)
python scripts\xtb_gaps.py             # data/gap.csv + data/geom/ (1002 xtb runs, 14 workers)
python scripts\xtb_molden.py           # data/ct.csv (CT index, --molden)
python scripts\build_anchors.py        # data/anchors.csv (13 cited anchors, fresh xtb gaps)
python scripts\anchor_descriptors.py   # data/anchor_descriptors.csv
python scripts\calibrate.py            # main gate (FAIL)
python scripts\calibrate_final.py      # rescue -> calibration.md + fit_coeffs.json + residuals pngs
python scripts\topology_h3.py          # rescue+topo fit -> topology_h3_report.md + fit_coeffs.json
python scripts\descriptors.py          # data/descriptors.csv + descriptor_rationale.md
python scripts\models.py               # model_report.md + model_predictions.csv + figs/
python scripts\candidates.py           # candidates.csv + candidates_summary.md + precursors.csv (rescue+topo ranking)
python scripts\bench_handoff.py        # bench_handoff.md + measurements_template.csv (top-5)
python scripts\verification.py         # verification_report.md (audit a-f)
python scripts\h3_check.py             # H3 matched-pair test (para-meta = +14.8 nm with the topology term)
python scripts\falsifier_dryrun.py     # falsifier_dryrun_report.md (synthetic end-to-end falsifier)
python scripts\fig_h3_flip.py          # figs/h3_para_meta_flip.png (H3 flip, rescue vs rescue+topo)
python scripts\fig_gap_conjlength.py   # figs/gap_vs_conjlength.png (H1 mechanism, library by core + anchors)
python scripts\fig_h2_donor.py         # figs/h2_donor_effect.png (H2 D+A vs A-only, 7 groups)
python scripts\ood_calibration.py      # ood_calibration_report.md (transfer + OOD-only fit, stress test)
python -m pytest tests\test_pipeline.py  # 22 unit + data-integrity tests (all pass)
```

Fallbacks are logged in `log.md` (pip xtb failure → GitHub binary; Butina API change → ClusterData;
malononitrile kekulization → arylidene form; H2 donor-only limitation; H3 matched-pair negative →
flipped only by the topology term, see §10).

## 13. File index

| path | content | provenance |
|---|---|---|
| data/library.csv | 1002-molecule library | computed (enumeration) |
| data/gap.csv | xtb gaps + BLA, 1002 rows | computed (xtb_gfn2) |
| data/geom/*.xyz | optimized geometries | computed (xtb) |
| data/ct.csv | CT index, 1002 rows | computed (xtb --molden) |
| data/descriptors.csv | 14 descriptors, 1002 rows | computed |
| data/descriptor_rationale.md | descriptor dictionary + σ_p table | computed + assumed |
| data/anchors.csv | 13 cited anchors | anchor (cited) + computed gap |
| data/anchor_descriptors.csv | anchor descriptors | computed |
| data/calibration.md | calibration gates, robustness check + topology comparison | computed (OLS) |
| data/topology_h3_report.md | H3 topology-term test (fits, LOSO, matched-pair flip, t-stats) | computed |
| data/fit_coeffs.json | rescue + rescue+topo coefficients | computed |
| data/model_report.md | model vs baseline LOSO results | computed |
| data/model_predictions.csv | per-anchor predictions | computed |
| data/candidates.csv | ranked candidates + flags | computed |
| data/candidates_summary.md | candidate/H2 summary | computed |
| data/precursors.csv | 146 precursor rows | computed + assumed availability |
| data/bench_handoff.md | top-5 recipes + controls + falsifier | computed |
| data/measurements_template.csv | 625 rows, measured_* blank | to fill (bench) |
| data/verification_report.md | adversarial audit (a)-(f) | computed (independent oracles) |
| data/falsifier_dryrun_report.md | synthetic falsifier dry-run (F1/F2 detection + baseline) | computed + estimated (noise) |
| data/ood_calibration_report.md | out-of-domain transfer + OOD-only fit (thin-data stress test) | computed |
| tests/test_pipeline.py | 22 unit + data-integrity tests | computed |
| requirements.txt | pinned dep floors (pytest/numpy/rdkit/sklearn/scipy/matplotlib) | computed |
| .github/workflows/ci.yml | GitHub Actions pytest regression gate | computed |
| figs/pred_vs_meas.png, figs/lmax_vs_conjlength.png, figs/residuals*.png, figs/h3_para_meta_flip.png, figs/gap_vs_conjlength.png, figs/h2_donor_effect.png | figures (H3 flip, H1 gap mechanism, H2 donor effect) | computed |
| log.md | experiment log, entries 01-54 | logged |
| scripts/*.py | pipeline | computed |
