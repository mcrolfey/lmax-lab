# Candidates summary

Library: 1002 molecules; in-domain (excl. azo-linker + malononitrile acceptor): 625.
**WARNING: the ranking model does not pass validation robustly (scaffold-LOSO R2 = 0.862, worst 0.528 with one anchor removed, needs 0.85). This ranking is illustrative only.**

Ranking model: rescue + topology Emax = 0.9512*gap + -0.0244*ncp + -0.3005*topo + 1.5600 (data/fit_coeffs.json; t_topo=-2.29, scaffold-LOSO R2 0.862, class-LOSO R2 0.876, MAE 10.1 nm; data/topology_h3_report.md).
Top-25 (in-domain, pred lmax): scaffolds represented = 11 (gate >=8: PASS).
Butina-25 (ECFP4 r=2 1024-bit, Tanimoto SIMILARITY cutoff 0.6 = distance 0.4; rdkit ClusterData): clusters = 226; representatives used = 25; scaffolds = 14.

## H2 monotonicity (donor+acceptor together red-shift vs either alone; in-domain)
NOTE: library acceptor set has no H -> true donor-only (acceptor-free) molecules do not exist;
H2 = mean(D+A) > mean(A-only, donor==H); D-only reference = n/a (documented limitation).
| core | pattern | n(D+A) | mean lmax(D+A) | mean lmax(D-only) | mean lmax(A-only) | mean lmax(ref) | monotonic |
|---|---|---|---|---|---|---|---|
| benzene | meta | 75 | 353 | nan | 285 | n/a | YES |
| benzene | para | 75 | 366 | nan | 300 | n/a | YES |
| biphenyl | para | 75 | 447 | nan | 346 | n/a | YES |
| diazine | para-like | 75 | 408 | nan | 429 | n/a | no |
| phenylene_ethynylene | para | 75 | 489 | nan | 368 | n/a | YES |
| phenylene_vinylene | para | 75 | 501 | nan | 412 | n/a | YES |
| thiophene | alpha,alpha | 75 | 390 | nan | 327 | n/a | YES |

H2 monotonic in 6/7 (core, pattern) groups.
Flag column `h2_ok_core_pattern` in candidates.csv = 1 for molecules whose (core,pattern) group is monotonic.

## Flags (assumed thresholds, documented)
- air_sensitive: donor in {NH2,NMe2,NEt2,PhNH} -> 672 molecules flagged.
- low_solubility: Crippen logP>4.5 OR MW>350 -> 145 molecules flagged.
- sa_score: rdkit Contrib SAScore (1=best, 10=worst); range in library: 1.09-3.90.

## Precursors: 146 rows in data/precursors.csv (roles: core/donor/acceptor/linker/reagent/auxiliary; ~150 target).