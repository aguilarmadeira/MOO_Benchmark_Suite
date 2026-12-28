# Validation of release 2.1.0

Environment: GNU Octave 8.4.0, Python 3 with numpy, scipy, mpmath and moocore. All modules were built and validated again, except 03, where only the year of a citation in a comment changed.

- `certificates/`: checks of each wrapper (237 instances, 0 with a failed check). The log of module 03 is that of 2.0.x, because its code did not change.
- `public/`: `bash verification/run_verification.sh` for all families, run in batches (28 verifiers, 0 failures). They read only the published wrappers, fronts and catalogue.
- **Reference fronts.** All were computed again except those of module 03. 196 are identical to those of 2.0.2, byte by byte, and 41 changed: they are in the table of `docs/POSITION_OF_THE_OPTIMUM.md`.
- **Coverage.** `public/COVERAGE_check.log`: the 122 sampled references against their true fronts, the 17 indicator references added in 2.1.0 and `front_hypervolume`.
- **Kursawe C.** The reference is a union (see `docs/REFERENCE_FRONTS.md`). None of its 5370 points is dominated by any of 100000 reserved Halton points.
- **Position of the optimum.** The 129 positions of `KNOT_DISTANCES.csv` were read back from the wrappers. In all 237 instances an admissible point dominates the centre of the box. The smallest gain is 0.0059 (dtlz4n2_c_2D).
- **Unchanged wrappers.** The 54 instances with the optimum on the bound differ from those of 2.0.2 only in a comment, the year of a citation.
