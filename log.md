# Experiment Log — lmax-lab

All tool calls logged with timestamp + result summary. Units: eV, nm. Emax(eV) = 1239.84 / λ_max(nm).

| # | Timestamp (local) | Tool / action | Result summary |
|---|---|---|---|
| 01 | 2026-12-18 (earlier session) | env check: python, pip list | Python 3.13.12; rdkit 2026.9.3, numpy 2.4.4, scipy 1.18.1, pandas 3.1.1, matplotlib 3.11.2 present |
| 02 | 2026-12-18 (earlier session) | pip install scikit-learn | Installed sklearn 1.10.0 (was missing → fallback logged: installed via pip) |
| 03 | 2026-12-18 (earlier session) | pip xtb package build | FAILED — meson could not find Fortran toolchain → FALLBACK: prebuilt Windows binary from GitHub releases |
| 04 | 2026-12-18 (earlier session) | download + extract xtb-bleed-windows-x86_64-openblas.zip | Extracted to scripts\xtdist\stage; copied bin\xtb.exe → repo root bin\xtb.exe (v6.8.0, 745d5a2); param_gfn2-xtb.txt confirmed present |
| 05 | 2026-12-18 (earlier session) | xtb smoke test: scripts\test.xyz, `bin\xtb.exe --gfn2 --opt` | CONVERGED (.xtboptok written, gnorm ~1e-7). stdout format verified vs scripts\test_out.txt: table cols #/Occupation/Energy-Eh/Energy-eV; HOMO/LUMO annotated inline. Benzene HOMO -10.7120 eV, LUMO -10.2025 eV |
| 06 | 2026-12-18 (earlier session) | repo inventory + git status | bin/, data/, figs/, scripts/ present; 9 uncommitted entries |
| 07 | 2026-12-18 13:56:30 | cleanup stray xtb artifacts from repo root (.xtboptok, charges, wbo, xtbopt.log, xtbopt.xyz, xtbrestart, xtbtopo.mol) + scripts\bin_xtb.zip (37 MB leftover download) | Removed; repo root clean |
| 08 | 2026-12-18 13:56:30 | write log.md | Created experiment log with entries 01–07 |
