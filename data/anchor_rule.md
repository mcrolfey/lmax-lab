# Rule for reference wavelengths (written 2026-12-27, committed before the refit)

1. **Band.** Use the longest-wavelength resolved peak with molar absorptivity e >= 1000 M^-1 cm^-1 (log e >= 3.0).
   Weaker bands (forbidden pi-pi*, n-pi*) are skipped. The same definition applies to every molecule.
2. **Solvent.** Prefer ethanol/alcohol (the solvent the library predictions assume). Otherwise use any named solvent.
3. **Source.** The number must be on a page or in a data file that was actually read, for that exact molecule, with the solvent
   named. Search-engine summaries, close analogues and uncited values do not count.
4. **No source, no anchor.** A molecule that fails 1 or 3 is dropped, whatever that does to the score.
5. **Scoring.** The gate is unchanged: scaffold-LOSO R2 (Emax) >= 0.85 for Emax = a*gap + b*n_conj + c on the pi anchors.
   A pass counts as robust only if R2 also stays >= 0.85 when any single anchor is removed.
6. The score is reported whatever it is.

Not blind: trial scores in `anchor_wavelength_check.md` were seen before this rule was written. They ranged from 0.21 to 0.92 depending
on benzene. The cutoff of 1000 is the usual rough dividing line between weak and allowed bands, not a value tuned to the score.
