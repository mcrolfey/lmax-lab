# Reference wavelength check (2026-12-27)

This is the check of the OLD values. `anchors.csv` has since been replaced using `anchor_rule.md`. OMLC = PhotochemCAD spectra at omlc.org; PubChem = its experimental-properties records;
NIST = WebBook UV data (solvent often not stated).

| id | compound | used (nm) | found (nm) | verdict |
|---|---|---|---|---|
| A01 | benzene | 254 | 254.8 cyclohexane, weak (OMLC) | value right, band inconsistent with the other acenes |
| A02 | naphthalene | 320 | 275 cyclohexane (OMLC), 275.5 alcohol (PubChem) | **WRONG**: absorption at 321 is ~1% of the 275 band |
| A03 | anthracene | 375 | 376 cyclohexane (OMLC) | OK (356 is slightly stronger) |
| A04 | tetracene | 475 | 474 toluene (search summary of a paper) | OK |
| A05 | pentacene | 570 | 576 benzene, 577 toluene (search summaries); 593.5 (NIST, solvent not stated) | slightly low |
| A06 | bithiophene | 303 | ~303 (PMC9828566); 302 (NIST) | OK |
| A07 | terthiophene | 352 | ~354 (PMC9828566) | OK |
| A08 | quaterthiophene | 392 | ~392 (PMC9828566) | OK |
| A09 | sexithiophene | 432 | ~436 (PMC9828566) | OK |
| A10 | 4-nitroaniline | 380 | 374-375 ethanol (PubChem) | slightly high |
| A11 | 3-nitroaniline | 365 | 374-375 ethanol (PubChem); 394 (NIST, solvent not stated) | **LOW** |
| A12 | 4-nitrophenol | 317 | 318 (NIST); 316-320 at pH 5.4 (Sigma, search summary) | OK |
| A13 | N,N-dimethyl-4-nitroaniline | 386 | 387 and 408 (NIST, solvent not stated) | plausible, not settled |
| A14 | azobenzene | 319 | 319 benzene (OMLC) | OK |
| A15 | 4-aminoazobenzene | 384 | 384 alcohol (PubChem) | OK |
| A16 | 4-dimethylaminoazobenzene | 450 | 410 alcohol (PubChem); 392 (NIST, solvent not stated) | **WRONG** |
| A17 | methyl red | 430 | 410, yellow form (Wikipedia, citing Sigma) | doubtful |
| A18 | malononitrile | 267 | 267 water, log e = 0.5 (PubChem) | **UNUSABLE**: e is about 3, far too weak for a main band |
| A19 | benzylidenemalononitrile | 305 | ~300 (search summary only) | plausible, not confirmed |
| A20 | 4-nitrobenzylidenemalononitrile | 310 | nothing found | not confirmed |
| A21 | 4-(dimethylamino)benzylidenemalononitrile | 440 | 424-433 for a close analogue (PMC9071261) | plausible, may be high |

## Effect on the calibration (13 pi anchors, gap + conjugation model, scaffold-LOSO R2, gate 0.85)

Trial set: A02 275, A04 474, A05 576, A07 354, A09 436, A10 375, A11 374. Columns: model, R2, MAE (nm).

    all, benzene 254 base 0.209 28.3 topo 0.171 27.9
    all, benzene 204 base 0.877 21.3 topo 0.868 18.3
    all, benzene 196 base 0.918 20.0 topo 0.912 17.2
    all, no benzene base 0.807 21.5 topo 0.787 17.8

Current values give 0.624. The benzene 204 and 196 rows use its strong short-wavelength band. 204 nm is a textbook value not
checked here; 196 is the NIST condensed-phase peak. The result hinges on benzene, so a pass obtained by
choosing its band after seeing the score is not evidence that the model works.

Para vs meta: 4- and 3-nitroaniline both come out at 374-375 nm in ethanol, so this pair does not support H3 (readme since corrected).
