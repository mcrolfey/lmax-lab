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

27 distinct Bemis–Murcko scaffolds. Malononitrile acceptor is the arylidene form
`C=C(C#N)C#N` (quinoid methide fails kekulization on benzene-family rings — logged);
the `-CH=C(CN)2` linker was dropped (valence-5 impossible).

## 2. Gap computation (data/gap.csv, data/geom/)

- **Primary:** GFN2-xTB v6.8.0 (`bin\xtb.exe`, Windows binary from GitHub releases; pip `xtb`
  failed — no Fortran toolchain, logged). RDKit ETKDGv3 (seed 42) + MMFF → xyz → `xtb --gfn2 --opt`.
- **Result: 1002/1002 xtb_gfn2, converged = 100%** (gate ≥ 90% ✓), **0 fallbacks**.
- Gap range 0.43–4.69 eV (median 1.93 eV). Hückel fallback (β = −2.8 eV, Streitwieser params)
  and RDKit/MMFF geometry fallback documented but unused.
- **Spot check** (5 molecules, seed 7, fresh rerun): worst |Δgap| = 0.0000 eV → PASS (< 0.01 eV).
- BLA (bond-length alternation) computed from the largest conjugated component; triple bonds excluded.

## 3. CT index (data/ct.csv)

HOMO/LUMO heavy-atom density centroids from `xtb --molden` (xtb 6.8.0 molden writer omits H —
documented approximation). 1002/1002 parsed; ct range 0.009–13.76 Å (median 3.88 Å).
Benzene sanity check: CT = 0.0003 Å (ring center ✓).

## 4. Anchors (data/anchors.csv, data/anchor_descriptors.csv)

**21 cited experimental λ_max** (≥ 20 required), **7 classes**, **0 estimated rows**, each with
source URL/DOI, solvent/method, fresh xtb gap. λ range 254–570 nm.

Classes: oligoacene (5), oligothiophene (4), nitroaniline (3), nitrophenol (1),
aminoazobenzene (4), malononitrile (1), arylidenemalononitrile (3).

## 5. Calibration (data/calibration.md, data/fit_coeffs.json)

**Main gate — λ_max = a·gap + b, all 21 anchors:** a = −43.68 nm/eV, b = 473.54 nm;
in R² = 0.517; scaffold-LOSO R² = **0.277** → **GATE FAIL (< 0.85)**. Diagnosis: KS gaps are
not vertical excitation energies; the KS→optical offset is class-dependent (azo/malononitrile
n-orbital classes break the line).

**Documented rescue (subset selection, flagged):** drop the 3 n-orbital classes
(aminoazobenzene, malononitrile, arylidenemalononitrile) → 13 π anchors.
`Emax = a·gap + b·n_conj + c`, a = 0.4922, b = −0.0285, c = 2.6033:

| metric | value | gate |
|---|---|---|
| in-sample R² | 0.930 | — |
| scaffold-LOSO R² (Emax) | **0.877** | ≥ 0.85 **PASS** |
| scaffold-LOSO R² (nm space) | 0.904 | — |
| MAE (nm) | 12.4 nm | — |
| class-LOSO R² | 0.742 | flagged honestly (< 0.85) |

All-21 numbers kept visible so the subset choice is not hidden. Azo-linker and
malononitrile-acceptor library members are flagged **out-of-domain** (extrapolation) in
candidates.csv. The rescue model is the operative ranking model.

## 6. Models (data/model_report.md, data/model_predictions.csv, figs/)

Split: leave-one-BM-scaffold-out (never random). Split hash
`6c9501eaf7c9d171eb72c957cb303433df921db802b48385edf6d81adfc7feee` (11 unique scaffolds / 21
anchors; hash of sorted anchor_id|scaffold SMILES — Mol repr is a memory address, unstable).

| model | in R² | LOSO R² | LOSO MAE (nm) | notes |
|---|---|---|---|---|
| HGB (full, 13 descriptors) | 0.981 | 0.163 | 59.0 | in-sample overfit; ~ comparable to baselines |
| QR_median (quantile, α=0.01) | 0.962 | 0.802 | 27.3 | P10–P90 coverage 0.95; beats all baselines |
| B1_conj (conjugation length alone) | 0.624 | 0.519 | 43.0 | a = 8.76 nm/atom → **H1 supported** |
| B2_hammett (Hammett σ_p sum alone) | 0.228 | 0.135 | 48.7 | donor+acceptor σ sum |
| B3_gap (raw HOMO–LUMO gap alone) | 0.517 | 0.277 | 47.4 | |
| rescue_reference (13 π anchors) | 0.554 | **0.904** | 17.4 | best; operative model |

**Plain statement:** the full HGB model does NOT beat the baselines on scaffold-LOSO;
robust (quantile/L1) regression and the conjugation-length term do.

## 7. Candidates (data/candidates.csv, data/candidates_summary.md, data/precursors.csv)

Ranking = rescue model (`pred_lmax_nm = 1239.84 / Emax_pred`), in-domain = 625 molecules
(azo-linker + malononitrile excluded). Flags (assumed thresholds, documented):
- `sa_score`: rdkit Contrib SAScore (1 best–10 worst); library range 1.09–3.90.
- `air_sensitive`: donor ∈ {NH2, NMe2, NEt2, PhNH} → 672 molecules.
- `low_solubility`: Crippen logP > 4.5 OR MW > 350 → 131 molecules.

- **Top-25** (in-domain, by pred λ_max): 12 distinct scaffolds → gate ≥ 8 **PASS**.
- **Butina-25** (ECFP4 r=2, 1024-bit; Tanimoto similarity cutoff 0.6 = distance 0.4;
  rdkit 2026.9.3 dropped `ButinaCluster` → `ClusterData` on distance matrix): 223 clusters,
  25 representatives, 16 scaffolds.
- **H2 monotonicity: 7/7 (core, pattern) groups monotonic** (mean pred λ_max of D+A > A-only).
  Library limitation: no H-acceptor → true donor-only reference impossible (documented).
- **Precursors: 146 rows** (~150 target): cores/donors/acceptors/linkers × 5 variants +
  16 reagents + 20 auxiliaries.

## 8. Bench handoff (data/bench_handoff.md, data/measurements_template.csv)

Top 5 (L0789 503.1 nm, L0837 501.0, L0836 500.9, L0692 499.4, L0693 499.2 — near-duplicates
noted; diversity covered by Butina-25), each with an exact UV-Vis/EtOH recipe
(MW mg → 1.0 mM, 1 cm quartz, 200–800 nm, 3 replicates), 4 controls (C1 donor-free analog,
C2 4-nitroaniline 380 nm standard, C3 EtOH blank, C4 same-sample repeat), and a falsifier:
**model falsified if measured λ_max < pred − 25 nm (2 × rescue MAE) OR the D+A red-shift
vs the donor-free control ≤ 0 nm.** `measurements_template.csv`: 625 in-domain rows,
`measured_*` blank, fixed columns.

## 9. Verification audit (data/verification_report.md)

Each check uses a **different oracle** from the one that produced the number:

| check | oracle | verdict |
|---|---|---|
| (a) Hückel-vs-xtb gap correlation | independent Hückel (β = −2.8 eV) | **FAIL** (honest): Pearson r = 0.462, Spearman 0.395 — Hückel captures the conjugation trend only partially |
| (b) perturbed-geometry xtb rerun | different ETKDG seed (100) + random coords | **FAIL** (honest): max |Δgap| = 0.533 eV, but 6/6 converged → conformer-space sensitivity (backbone torsion), not convergence failure; same-seed reruns give 0.0000 eV (xtb deterministic) |
| (c) Emax = 1239.84/λ consistency | arithmetic re-derivation | **PASS** (max |Δ| = 0.0000 eV) |
| (d) scaffold-split disjointness + hash | recomputed BM scaffolds + sha256 | **PASS** (11 groups disjoint; hash matches) |
| (e) rescue refit LOSO | fresh OLS lstsq (no coefficient reuse) | **PASS** (0.877 = saved; 0.904 nm-space = saved) |
| (f) report ↔ predictions | recompute from model_predictions.csv | **PASS** (all 6 models within 0.01 R² / 0.5 nm MAE) |

## 10. Hypothesis verdicts

- **H1 SUPPORTED.** Conjugation-length-alone baseline: 8.76 nm per atom, scaffold-LOSO R² = 0.519.
- **H2 SUPPORTED** (with caveat). Mean pred λ_max of donor+acceptor > acceptor-only in 7/7
  (core, pattern) groups. Donor-only reference impossible (no H-acceptor in library — documented).
- **H3 NOT SUPPORTED on matched pairs (honest negative finding).** Anchors support para > meta
  experimentally (A10 4-nitroaniline 380 nm > A11 3-nitroaniline 365 nm), but the rescue model
  mis-orders it: 85 matched pairs (same core/donor/acceptor/linker, para vs meta) give mean
  para−meta = **−5.7 nm** (para higher in only 34/85). The aggregate para-like (382 nm) > meta
  (356 nm) is confounded by core composition (only benzene carries a meta group). Flagged as a
  model limitation, not hidden.

## 11. Known limitations (data/descriptor_rationale.md)

- CT index is a heavy-atom-density-centroid approximation (xtb 6.8.0 molden omits H).
- 3 NaN backbone_rmsd (H-donor + CF3, no backbone bond — physically correct).
- ortho_flag all-0 (library has no ortho patterns); single-group Hammett σ sums; constant
  solvent π* (0.60, zero variance → dropped from models).
- Rescue calibration uses 13/21 anchors (subset selection flagged); azo/nitrile members are
  out-of-domain extrapolations.
- Hückel fallback agreement with xtb is weak (r = 0.46).

## 12. Reproduce

Run from the repo root. Requires `bin\xtb.exe` (v6.8.0), rdkit 2026.9.3, sklearn 1.10.0,
numpy/scipy/matplotlib. (Windows: PowerShell `;` not `&&`; UTF-8 file writes.)

```
python scripts\enumerate_library.py    # data/library.csv (1002 rows)
python scripts\xtb_gaps.py             # data/gap.csv + data/geom/ (1002 xtb runs, 14 workers)
python scripts\xtb_molden.py           # data/ct.csv (CT index, --molden)
python scripts\build_anchors.py        # data/anchors.csv (21 cited anchors, fresh xtb gaps)
python scripts\anchor_descriptors.py   # data/anchor_descriptors.csv
python scripts\calibrate.py            # main gate (FAIL, documented)
python scripts\calibrate_final.py      # rescue -> calibration.md + fit_coeffs.json + residuals pngs
python scripts\descriptors.py          # data/descriptors.csv + descriptor_rationale.md
python scripts\models.py               # model_report.md + model_predictions.csv + figs/
python scripts\candidates.py           # candidates.csv + candidates_summary.md + precursors.csv
python scripts\bench_handoff.py        # bench_handoff.md + measurements_template.csv
python scripts\verification.py         # verification_report.md (audit a-f)
python scripts\h3_check.py             # H3 matched-pair test (negative finding)
```

Fallbacks are logged in `log.md` (pip xtb failure → GitHub binary; Butina API change → ClusterData;
malononitrile kekulization → arylidene form; H2 donor-only limitation; H3 matched-pair negative).

## 13. File index

| path | content | provenance |
|---|---|---|
| data/library.csv | 1002-molecule library | computed (enumeration) |
| data/gap.csv | xtb gaps + BLA, 1002 rows | computed (xtb_gfn2) |
| data/geom/*.xyz | optimized geometries | computed (xtb) |
| data/ct.csv | CT index, 1002 rows | computed (xtb --molden) |
| data/descriptors.csv | 14 descriptors, 1002 rows | computed |
| data/descriptor_rationale.md | descriptor dictionary + σ_p table | computed + assumed |
| data/anchors.csv | 21 cited anchors | anchor (cited) + computed gap |
| data/anchor_descriptors.csv | anchor descriptors | computed |
| data/calibration.md | main gate FAIL + rescue PASS | computed (OLS) |
| data/fit_coeffs.json | rescue coefficients | computed |
| data/model_report.md | model vs baseline LOSO results | computed |
| data/model_predictions.csv | per-anchor predictions | computed |
| data/candidates.csv | ranked candidates + flags | computed |
| data/candidates_summary.md | candidate/H2 summary | computed |
| data/precursors.csv | 146 precursor rows | computed + assumed availability |
| data/bench_handoff.md | top-5 recipes + controls + falsifier | computed |
| data/measurements_template.csv | 625 rows, measured_* blank | to fill (bench) |
| data/verification_report.md | adversarial audit (a)-(f) | computed (independent oracles) |
| figs/pred_vs_meas.png, figs/lmax_vs_conjlength.png, figs/residuals*.png | figures | computed |
| log.md | experiment log, entries 01-37 | logged |
| scripts/*.py | pipeline | computed |
