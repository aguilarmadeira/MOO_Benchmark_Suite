# Changelog

## 2.0.2 (2026-12-25)

One function changes, WFG1 (7 instances). The other 230 wrappers are identical to those of 2.0.1. The reference fronts and their certification are unchanged.

- **WFG1**: a distance variable with |y_i − 0.35| ≤ 4 eps (y_i = z_i/(2i)) is taken to be at its optimum. Before, the front was reached only at one floating-point value of each continuous distance variable. At the values next to it, the power of 0.02 in the definition raised the objectives by about 0.1 or more: with the positions at 0 and the four distance variables one unit in the last place above the optimum, `wfg1_c_8D` returned (0.38, 0.38, 6.38) instead of (0, 0, 6). Farther than 4 eps the values are the same as in 2.0.1. In D, K and DK no value changes. MOO_Prob_Matlab 1.1.1 uses the same tolerance.
- **README**: new note on the sensitivity at the distance optimum (WFG1, DTLZ5, DTLZ5n2, ZDT6). The note on WFG1 in MOO_Prob_Matlab now names release 1.1.1, which completes the correction of 1.1.0.
- `docs/FRONTS_AND_WFG_AUDIT.md`, section 14, and the `provenance` of WFG1 in `catalogue.csv`: same corrections.
- `verification/logs/2.0.2/`: checks of this release.
- `CITATION.cff` (version 2.0.2) and the README give the DOI of all versions. `LICENSE-docs` (title) and `SHA256SUMS` updated.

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
