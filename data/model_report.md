# Model report — lambda_max prediction from descriptors (13 anchors)

Target: lambda_max (nm). Split: leave-one-BM-scaffold-out (never random).
Split hash (sha256 of sorted anchor_id|scaffold): `c4d4fdfd3918791c2296a97e75d75428369242211978dbc2815c515462d76e1c`
Unique BM scaffolds: 7/13; NaN column-median filled: 5 cells (backbone_dihedral_rmsd of the oligoacenes: no backbone bond).
Dropped feature: solvent_pi_star (constant 0.60, zero variance).

| model | in R2 | in MAE(nm) | LOSO R2 | LOSO MAE(nm) | notes |
|---|---|---|---|---|---|
| HGB | 0.965 | 8.0 | -0.774 | 102.3 |  |
| QR_median | 0.999 | 1.3 | 0.639 | 38.2 | pinball_in=0.657 pinball_loso=19.107 P10-P90 coverage=0.92 alpha=0.01 |
| B1_conj | 0.745 | 37.0 | 0.323 | 59.9 | a=18.4322 b=132.496 |
| B2_hammett | 0.046 | 54.9 | -0.312 | 73.3 | B2 uses donor+acceptor sigma_p SUM (Hammett sum alone); a=-50.5105 b=370.095 |
| B3_gap | 0.446 | 45.9 | -0.301 | 72.2 | a=-51.5271 b=482.090 |
| rescue_reference | -2.534 | 88.5 | 0.825 | 32.2 | Emax=a*gap+b*ncp+c, pi anchors; loso_r2_coeff from calibration.md (Emax space); loso_r2/mae recomputed in nm space on the pi-anchor subset |

## Verdict
- Full HGB model: LOSO scaffold R2 = -0.774 -> **WORSE than all baselines**. In-sample R2 = 0.965 (MAE 8.0 nm) is overfit: 13 anchors / 13 descriptors cannot support 200 boosting iterations.
- Quantile regression (median, alpha=0.01): LOSO R2 = 0.639, MAE 38.2 nm -> beats all baselines; P10-P90 interval coverage 0.92.
- Baselines: conjugation-alone (B1) R2=0.323 (18.43 nm per atom); Hammett-sum-alone (B2) R2=-0.312; gap-alone (B3) R2=-0.301.
- Rescue reference (pi anchors, Emax=a*gap+b*ncp+c): LOSO R2 = 0.825 (nm), 0.855 (Emax) -> gate >= 0.85 PASS but NOT ROBUST (calibration.md).
- Plain statement: full HGB is WORSE than all baselines; quantile regression beats all baselines.
- HGB/QR are fit on ALL anchors incl. the azo (n-orbital) class; the rescue subset excludes it, so its LOSO R2 is not directly comparable.
