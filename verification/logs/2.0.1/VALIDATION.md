# Validation of the changes of release 2.0.1

Environment: GNU Octave 8.4.0, Python 3.13.18, numpy 2.5.3, scipy 1.18.1, mpmath 1.4.1.

- `INDICATOR_build.log`, `INDICATOR_check.log`, `summary.txt`: `bash verification/run_verification.sh <this folder> INDICATOR`. The 7 sampled indicator references are rebuilt through the public wrappers and are identical to the stored files; all 13 pass the checks of `check_indicator.py`.
- `negative_controls/INDICATOR_neg.log`: the checker on a corrupted copy (one vector of `dtlz4_c_12D` scaled by 1.001, off the sphere; one vector removed from `dtlz4_d_12D`). Both are detected; exit code 1.
- Additional checks made during preparation, not scripted here: 100000 uniform points on the unit octant are within 0.022 of the indicator reference of `dtlz4_c_12D` (0.406 for the stored reference); 3000 random admissible points per instance dominate no indicator vector by more than 1e-9; `run_example.m` gives the same output as in 2.0.0 for `dtlz2_cd_12D`, and its hypervolume agrees with a Monte Carlo estimate (200000 points) for 2 to 5 objectives.
- The verifiers of 2.0.0 are unchanged. On the 2.0.1 files (new catalogue column), `WFG2` and `CROSS` were run again: exit 0.
- Suite name and comments in the wrappers: each of the 237 files of `core/` was compared with its 2.0.0 version. After removing the comments, exactly one line differs, `PB.suite`; no line that enters a function value changed.
