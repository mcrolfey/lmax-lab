# H3 topology-term test

Rescue (operative): Emax = a*gap + b*ncp + c, 13 pi anchors.
Test:              Emax = a*gap + b*ncp + d*topo + e,  topo = para_flag (through-conjugation).

## Coefficients (OLS, 13 pi anchors)

| model | a (gap) | b (ncp) | d (topo) | intercept | in R2 |
|---|---|---|---|---|---|
| current (gap+ncp) | 0.6171 | -0.0093 | n/a | 2.0526 | 0.852 |
| +topo | 0.5907 | -0.0161 | -0.1688 | 2.2523 | 0.861 |

topology coefficient t-stat = -0.78 (df=9); current-model residual MAE = 27.7 nm, +topo = 27.1 nm.

## LOSO comparison

| model | scaffold-LOSO R2 (Emax) | scaffold-LOSO R2 (nm) | MAE (nm) | class-LOSO R2 |
|---|---|---|---|---|
| current (gap+ncp) | 0.624 | 0.570 | 27.7 | 0.545 |
| +topo | 0.572 | 0.387 | 27.1 | -0.077 |

Gate (scaffold-LOSO >= 0.85): current FAIL; +topo FAIL.

## H3 matched-pair test (library in-domain, 85 pairs)

- current model: mean (para - meta) = -9.5 nm; positive in 30/85
- +topo model:   mean (para - meta) = +8.1 nm; positive in 61/85

## Verdict

+topo does NOT improve scaffold-LOSO (0.624 -> 0.572 Emax).
+topo FLIPS H3 ordering (para-meta -9.5 -> +8.1 nm).
topology coefficient t = -0.78 (NOT significant at |t|>2).