# Candidates summary

Library: 1002 molecules; in-domain (excl. azo-linker + malononitrile acceptor): 625.
Ranking model (promoted 2026-12-21): rescue + topology Emax = 0.4566*gap + -0.0362*ncp + -0.2283*topo + 2.8615 (data/fit_coeffs.json; t_topo=-1.68, class-LOSO 0.742->0.532 caveat, scaffold-LOSO 0.877->0.882; data/topology_h3_report.md).
Top-25 (in-domain, pred lmax): scaffolds represented = 10 (gate >=8: PASS).
Butina-25 (ECFP4 r=2 1024-bit, Tanimoto SIMILARITY cutoff 0.6 = distance 0.4; rdkit ClusterData): clusters = 223; representatives used = 25; scaffolds = 13.

## H2 monotonicity (donor+acceptor together red-shift vs either alone; in-domain)
NOTE: library acceptor set has no H -> true donor-only (acceptor-free) molecules do not exist;
H2 = mean(D+A) > mean(A-only, donor==H); D-only reference = n/a (documented limitation).
| core | pattern | n(D+A) | mean lmax(D+A) | mean lmax(D-only) | mean lmax(A-only) | mean lmax(ref) | monotonic |
|---|---|---|---|---|---|---|---|
| benzene | meta | 75 | 352 | nan | 313 | n/a | YES |
| benzene | para | 75 | 370 | nan | 327 | n/a | YES |
| biphenyl | para | 75 | 422 | nan | 367 | n/a | YES |
| diazine | para-like | 75 | 391 | nan | 388 | n/a | YES |
| phenylene_ethynylene | para | 75 | 445 | nan | 384 | n/a | YES |
| phenylene_vinylene | para | 75 | 453 | nan | 406 | n/a | YES |
| thiophene | alpha,alpha | 75 | 378 | nan | 340 | n/a | YES |

H2 monotonic in 7/7 (core, pattern) groups.
Flag column `h2_ok_core_pattern` in candidates.csv = 1 for molecules whose (core,pattern) group is monotonic.

## Flags (assumed thresholds, documented)
- air_sensitive: donor in {NH2,NMe2,NEt2,PhNH} -> 672 molecules flagged.
- low_solubility: Crippen logP>4.5 OR MW>350 -> 131 molecules flagged.
- sa_score: rdkit Contrib SAScore (1=best, 10=worst); range in library: 1.09-3.90.

## Precursors: 146 rows in data/precursors.csv (roles: core/donor/acceptor/linker/reagent/auxiliary; ~150 target).