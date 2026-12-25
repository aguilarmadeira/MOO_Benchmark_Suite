# Validation of the changes of release 2.0.2

Environment: GNU Octave 8.4.0, Python 3 with numpy, scipy and mpmath.

- **Search in all 237 instances.** Up to 12 points of each stored front were evaluated by the wrappers, and again after moving each continuous variable by 1, 2 and 8 units in the last place in both directions. Finite variables have no neighbouring values, so in D, K and DK only the front points themselves were checked. The largest changes caused by a distance variable were 0.16 (WFG1), 0.042 (DTLZ5), 0.033 (DTLZ5n2) and 0.0021 (ZDT6). In all other problems they were below 1e-11.
- **Rounding or definition.** At the points with the largest changes, the wrappers were compared with a high-precision evaluation (60 digits or more) of the same formulas. In the problems other than WFG1 the difference was below 2e-12, so the changes in DTLZ5, DTLZ5n2 and ZDT6 come from the definition of the problems.
- **WFG1.** With the tolerance of 4 eps, `wfg1_c_8D` returns the values of the optimum when z_5, z_6, z_7 and z_8 are moved, one at a time, by up to 3, 17, 4 and 2 units in the last place. In 2.0.1 a single unit was enough to leave the front.
- **WFG1, stored fronts.** The points of the seven reference fronts were evaluated with the wrappers of 2.0.1 and 2.0.2: the values are equal.
- **Other wrappers.** The other 230 files of `core/` are identical to those of 2.0.1.
- `CROSS_check_c.log`, `summary.txt`: `bash verification/run_verification.sh <folder> CROSS`, exit 0. The other verifiers do not read WFG1 and were not run again.
