# Model report — lambda_max prediction from descriptors (21 anchors)

Target: lambda_max (nm). Split: leave-one-BM-scaffold-out (never random).
Split hash (sha256 of sorted anchor_id|scaffold): `7f6e4ee7e03275eddacfe4e0d60e57284a0d3312d4d8ec30ad553856ad70b26c`
Unique BM scaffolds: 11/21; NaN column-median filled: 7 cells (BLA A18; rmsd A01-A05, A18).
Dropped feature: solvent_pi_star (constant 0.60, zero variance).

| model | in R2 | in MAE(nm) | LOSO R2 | LOSO MAE(nm) | notes |
|---|---|---|---|---|---|
| HGB | 0.981 | 3.7 | 0.048 | 59.1 |  |
| QR_median | 0.865 | 14.2 | -0.542 | 73.6 | pinball_in=7.100 pinball_loso=36.824 P10-P90 coverage=1.00 alpha=0.01 |
| B1_conj | 0.481 | 44.1 | 0.291 | 49.0 | a=8.9072 b=250.087 |
| B2_hammett | 0.228 | 46.6 | 0.135 | 48.7 | B2 uses donor+acceptor sigma_p SUM (Hammett sum alone); a=-73.0628 b=379.103 |
| B3_gap | 0.469 | 38.4 | 0.273 | 46.0 | a=-42.6567 b=468.529 |
| rescue_reference | 0.226 | 47.3 | 0.570 | 39.5 | Emax=a*gap+b*ncp+c, 13 pi anchors; loso_r2_coeff from calibration.md (Emax space); loso_r2/mae recomputed in nm space on the 13-anchor subset |

## Verdict
- Full HGB model: LOSO scaffold R2 = 0.048 -> **WORSE than all baselines**. In-sample R2 = 0.981 (MAE 3.7 nm) is overfit: 21 anchors / 13 descriptors cannot support 200 boosting iterations.
- Quantile regression (median, alpha=0.01): LOSO R2 = -0.542, MAE 73.6 nm -> does NOT beat all baselines; P10-P90 interval coverage 1.00.
- Baselines: conjugation-alone (B1) R2=0.291 (8.91 nm per atom); Hammett-sum-alone (B2) R2=0.135; gap-alone (B3) R2=0.273.
- Rescue reference (13 pi anchors, Emax=a*gap+b*ncp+c): LOSO R2 = 0.570 (nm), 0.624 (Emax) -> gate >= 0.85 FAIL (calibration.md).
- Plain statement: full HGB is WORSE than all baselines; quantile regression does NOT beat all baselines.
- HGB/QR are fit on ALL 21 anchors incl. azo/nitrile (n-orbital) classes; the rescue subset excludes them, so its LOSO R2 is not directly comparable.
