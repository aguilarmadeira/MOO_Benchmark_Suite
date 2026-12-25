# Changelog

## 2.0.1 (2026-12-25)

The values of all 237 functions, the reference fronts (`reference_fronts/<instance>_front.csv`), their certification and the atlas are unchanged. In the wrappers (`core/`) only the suite name and comments changed (last items).

- **Indicator references for DTLZ4 and DTLZ4n2** (13 instances): `reference_fronts/indicator/<instance>_indicator.csv` and a new catalogue column `indicator_reference` (empty for the other 224 instances). The stored samples of these problems are correct but concentrated on the edges of the front (positions enter as x^100), so they bias IGD and IGD+. The indicator references sample the front uniformly in angle (continuous positions) or keep the distinct vectors nondominated in double (finite domains). See the README, section "How to use the references".
- **`verification/INDICATOR`**: `build_indicator.m` rebuilds the indicator references through the public wrappers; `check_indicator.py` checks them. Both run in `run_verification.sh` (family `INDICATOR`). Logs in `verification/logs/2.0.1/`, with a negative control.
- **`run_verification.sh`**: without a log dir the logs go to a new temporary folder (printed), instead of overwriting the release logs in `verification/logs/`.
- **`run_example.m`**: exact hypervolume for any number of objectives (before: 2 or 3 objectives only, and an error for 4 or 5 objectives as soon as a point entered the reference box); uses `indicator_reference` when present; prints the reference file used.
- **README, names of DTLZ5 and DTLZ6**: the collection's DTLZ5 (g = sum of x_i^0.1) is DTLZ6 in Deb et al. (2005), as its DTLZ6 is DTLZ7 there; the collection follows the numbering of the CEC 2002 paper.
- **README, distance optimum on the lower bound**: new note with the 8 base problems (54 instances) in which the optimum of the distance variables is at the lower bound.
- **Suite name in the wrappers**: `PB.suite` and the first comment line read `MOO Benchmark Suite v2` in all 237 files; the internal labels `(pilot)`, `(group A)` and `(phase 2)` were removed. No executable line that enters a function value was changed. Code that compares `PB.suite` with the old strings must be adapted.
- **Comments of the original functions inside the wrappers.** DTLZ1, DTLZ1_4, DTLZ1_5, DTLZ1n2: the commented alternative for g lacked the cosine term. DTLZ1–DTLZ6: M = 3 is fixed (the comment said M >= 2). WFG4: its shape is concave, not that of WFG1. WFG1–WFG5, WFG7, WFG8, MOP2, ZLT1: a sentence on an output c that does not exist was removed; ZDT1–ZDT4, ZDT6: so was the remainder of the same sentence. DTLZ2–DTLZ6: broken accent in a name.
- **Catalogue.** WFG4: `distance_landscape` gives 60 local minima per coordinate, 30 on each side of the global one (before: 30). MOP2 D, K, DK: `front_points_nondominated_double` is 69 (before: 59, the number of distinct vectors).
- **README, errata of the atlas** (four statements), source of BK1 (Binh and Korn, 1996) and wording on MOO_Prob_Matlab, whose release 1.1.0 corrects `r_nonsep` and the complex values of WFG1 at the optimum.
- **`docs/FRONTS_AND_WFG_AUDIT.md`** (new): proofs of the reference fronts, what is proved and what is computed, and comparison of the WFG functions with the AMPL models.
- **English throughout**: the Portuguese comments of 98 wrappers (ZDT, WFG, MOP2, ZLT1) and `verification/WFG3/WFG3_characterization.md` are now in English; the note was also shortened.
- **Wrappers, more comments**: the name of the IEEE journal in 83 files, the name Van Veldhuizen in 7, and the place of the catalogue (`catalogue.csv`) in all.
- **`.gitattributes`** (`* -text`): Git keeps the line ends of the files, so that `SHA256SUMS` stays valid in a clone on Windows.
- `LICENSE-docs`: title with the number of this release.
- `README.md`, `CITATION.cff` (version 2.0.1, date and DOI), `SHA256SUMS` updated.

## 2.0.0

First release of the suite: 237 instances, 35 base problems, seven variable-type patterns.
