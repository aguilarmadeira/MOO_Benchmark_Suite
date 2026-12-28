# Reference fronts: what is known and how it was verified

How to use the references in an article is in [REPORTING.md](REPORTING.md). The proofs are in [FRONTS_AND_WFG_AUDIT.md](FRONTS_AND_WFG_AUDIT.md).

## Status of each reference

| `certification_class` | instances | meaning |
|---|---|---|
| `front_certified_complete` | 105 | finite domain: the file is the complete Pareto front, established by analytical reduction, exhaustive enumeration of the reduced candidates, or both |
| `front_certified_sample` | 122 | the front is characterised (proof, see `FRONTS_AND_WFG_AUDIT.md`); the file is a sample of it, every point on the front |
| `reference_numerical_provisional` | 10 | numerical approximation; neither efficiency nor completeness is guaranteed |

The first two classes form the main collection (`collection_section = main`, 227 instances). The third is the complementary collection (`complementary_numerical`): Kursawe C, CD, CK and CDK, and WFG8 and WFG9 CD, CK and CDK.

`certificate_type` says how the comparisons behind a reference were made. It is independent of the class.

| `certificate_type` | instances | meaning |
|---|---|---|
| `symbolic` | 183 | nondominance follows from the structure of the family (proof) |
| `rational` | 25 | comparisons in exact rational arithmetic |
| `high_precision` | 19 | comparisons in 60-digit arithmetic, without rigorous control of the rounding: exhaustive enumeration or brute force in the 15 finite domains, and the test of the stored positions in the sampled fronts of WFG2 (C, CD, CK, CDK), which are characterised by a proof |
| `numerical` | 10 | numerical approximation |

`front_points_nondominated_double` counts the stored vectors that remain nondominated when compared in double precision. In some families it is smaller than `front_points`, because distinct efficient vectors can be closer than double precision.

**WFG9:** the double-precision evaluation of the wrappers has errors up to 3e-12 near the optimum. This comes from the conditioning of the original formulation, not from the references, whose vectors are exact.

## What "certified" and "complete" mean

- **Certified** means that the author established the status of the reference with a proof or with an exhaustive computation. It does not mean that an independent body confirmed it.
- In 181 instances (`independent_verification = generator_only`) the certificate was run with programs that are not part of this release. You cannot run those certificates again. You can read the proofs in [FRONTS_AND_WFG_AUDIT.md](FRONTS_AND_WFG_AUDIT.md), the statement of each certificate in the catalogue and its log in `verification/logs/`, and you can check the stored vectors with the public functions.
- In the other 56 instances (WFG2 to WFG9, `public`) scripts that read only the public files repeat the verification.
- **Complete** means that the file has the whole front of a finite domain, not a sample. In 15 of the 105 complete fronts the comparisons used 60-digit arithmetic without rigorous control of the rounding (`certificate_type = high_precision`), so they are not proved in exact arithmetic. Up to 2.0.2 the catalogue called these fronts `exact`.

## Provisional references

The 10 instances of the complementary collection have numerical reference sets, which are not guaranteed to be Pareto optimal nor complete. They may be improved in future releases.

- Do not use them as true fronts: no IGD, IGD+ or hypervolume gap.
- The hypervolume of a solver's own nondominated points, with a reference point fixed for all solvers, does not need the true front and remains valid.
- **`reference_warning`.** This column records how a reference was corrected; the reference concerned remains provisional.
  - `kursawe_c_3D`: the reference is the nondominated part of the union of a direct approximation, the references of the other Kursawe instances and that of 2.0.x. All these points are admissible in the C instance. In 2.0.0 a cross-check had found 245 of the 516 points of the direct approximation dominated by the others.

## Coverage of the samples

A sample can have all its points on the front and still represent it badly. The 122 sampled references were compared with their true fronts, with the objectives scaled by the ideal and the nadir of the true front. The program is `verification/COVERAGE/coverage.py`, and `coverage.csv` in the same folder has one row per instance.

- **Hypervolume deficit:** how much less hypervolume the sample has than the true front, in percent, with the reference point 1.1.
- **Largest hole:** the largest distance from a point of the true front to the nearest reference vector, found by a search over a dense set of points of the front.

**Limits:** a deficit above 1% or a largest hole above 0.05. 20 instances exceed a limit: the 7 sampled instances of DTLZ4 and DTLZ4n2, which have had an indicator reference since 2.0.1, and 13 that received one in 2.1.0. In the other 102 the deficit is at most 0.83% and the largest hole at most 0.039.

| problem | inst. | M | deficit (%) | largest hole | indicator reference in | its deficit (%) | its largest hole |
|---|---|---|---|---|---|---|---|
| ZDT1 | 4 | 2 | 0.03 | 0.011 | – | – | – |
| ZDT2 | 4 | 2 | 0.05 | 0.001 | – | – | – |
| ZDT3 | 4 | 2 | 0.04 | 0.006 | – | – | – |
| ZDT4 | 4 | 2 | 0.03 | 0.011 | – | – | – |
| ZDT6 | 4 | 2 | 0.36 | 0.008 | – | – | – |
| DTLZ1 | 4 | 3 | 0.07–0.24 | 0.002–0.006 | – | – | – |
| DTLZ2 | 4 | 3 | 0.18–0.55 | 0.003–0.007 | – | – | – |
| DTLZ3 | 4 | 3 | 0.18–0.55 | 0.003–0.007 | – | – | – |
| DTLZ4 | 4 | 3 | 10.44–21.99 | 0.222–0.407 | C, CD, CDK, CK | 0.39–1.75 | 0.004–0.022 |
| DTLZ5 | 4 | 3 | 0.42–0.83 | 0.004–0.007 | – | – | – |
| DTLZ6 | 4 | 3 | 0.19–0.74 | 0.004–0.011 | – | – | – |
| DTLZ1_4 | 4 | 4 | 0.14–0.47 | 0.015–0.035 | C, CD, CDK, CK | 0.09–0.34 | 0.013–0.027 |
| DTLZ1_5 | 4 | 5 | 0.39–0.80 | 0.091–0.201 | C, CD, CDK, CK | 0.15–0.23 | 0.062–0.066 |
| DTLZ3_4 | 4 | 4 | 0.17–2.04 | 0.004–0.045 | C, CD, CK | 0.64–1.37 | 0.026–0.041 |
| DTLZ3_5 | 4 | 5 | 1.83–3.48 | 0.092–0.130 | C, CD, CDK, CK | 0.88–2.15 | 0.069–0.098 |
| DTLZ1n2 | 3 | 2 | 0.04 | 0.000 | – | – | – |
| DTLZ2n2 | 3 | 2 | 0.05 | 0.000 | – | – | – |
| DTLZ3n2 | 3 | 2 | 0.05 | 0.000 | – | – | – |
| DTLZ4n2 | 3 | 2 | 2.26 | 0.038 | C, CD, CK | 0.46 | 0.004 |
| DTLZ5n2 | 3 | 2 | 0.05 | 0.000 | – | – | – |
| DTLZ6n2 | 3 | 2 | 0.05 | 0.001 | – | – | – |
| BK1 | 3 | 2 | 0.02–0.05 | 0.000–0.002 | – | – | – |
| Fonseca | 3 | 2 | 0.04–0.14 | 0.001–0.002 | – | – | – |
| MOP2 | 4 | 2 | 0.05–0.17 | 0.001–0.003 | – | – | – |
| ZLT1 | 4 | 3 | 0.08–0.63 | 0.005–0.023 | – | – | – |
| WFG1 | 4 | 3 | 0.14–0.36 | 0.027–0.054 | CD, CK | 0.06 | 0.005 |
| WFG2 | 4 | 3 | 0.08 | 0.018 | – | – | – |
| WFG3 | 4 | 3 | 0.14 | 0.003 | – | – | – |
| WFG4 | 4 | 3 | 0.48–0.49 | 0.006 | – | – | – |
| WFG5 | 4 | 3 | 0.47–0.49 | 0.006 | – | – | – |
| WFG6 | 4 | 3 | 0.49 | 0.006 | – | – | – |
| WFG7 | 4 | 3 | 0.49 | 0.006 | – | – | – |
| WFG8 | 1 | 3 | 0.49 | 0.006 | – | – | – |
| WFG9 | 1 | 3 | 0.49 | 0.006 | – | – | – |

10 of the 24 sampled instances with an indicator reference still exceed a limit with it, although it is better than the stored file: DTLZ1_5 and DTLZ3_5 in C, CD, CK and CDK, `dtlz3_4_c_12D` and `dtlz4_c_12D`. With four or five objectives no file of this size covers the front closely: even the evenly spread reference of `dtlz3_5_c_12D` has a deficit of 2.15%. For the hypervolume use the value of the front, given next. For IGD and IGD+ do not interpret differences smaller than the holes.

**Comparison.** For the 16 samples with four or five objectives, and for WFG1 CD and CK, an evenly spread reference with the same number of vectors was built and compared with the stored file: hypervolume deficit, IGD, IGD+, 95th percentile of the distances and largest distance found. The last four were measured on two independent sets of 200,000 points of the true front (20,000 of them for IGD+). A new reference is used only if it is better in every measure and in both sets. This holds in 17 of the 18 instances. In `dtlz3_4_cdk_12D` the stored file has smaller holes and stays the reference for all purposes. The values are in `verification/COVERAGE/comparison.csv`, made by `coverage.py compare`.

## Ideal and nadir of the true front

`front_ideal` and `front_nadir` have one value for each objective, separated by spaces: the best and the worst value of the objective over the true front (the limit value, where a piece of the front is open). Use them to scale the objectives. The stored reference attains them, except in 18 sampled instances: ZDT3, ZDT6, DTLZ6 and DTLZ6n2, and the mixed patterns of ZLT1. There the sample falls short by at most 0.7% of the range (`dtlz6_c_22D`). The columns are empty in the complementary collection.

## Hypervolume of the true front

`front_hypervolume` in the catalogue is the hypervolume of the true front of each of the 227 instances of the main collection, with the objectives scaled by its ideal and nadir and the reference point 1.1 in every objective. `front_hypervolume_source` says how it was obtained:

| source | instances | how |
|---|---|---|
| `formula` | 48 | closed form, for example 1.1^M − 1/M! for the simplex of DTLZ1 and 1.1³ − π/6 for the octant of the sphere |
| `numerical` | 74 | dense grids of the true front with extrapolation (M ≤ 3) or quasi-random integration (M = 4, 5); accurate to about 5e-5 |
| `complete_front` | 105 | hypervolume of the complete front |

No set of admissible points can exceed these values, apart from the rounding to five decimals and the error of the numerical ones. The ratio to the hypervolume of a sample can exceed 1: up to 1.036 in `dtlz3_5_c_12D` and 1.28 in `dtlz4_c_12D`.

## Indicator references of DTLZ1_4, DTLZ1_5, DTLZ3_4, DTLZ3_5 and WFG1

The stored references of 17 instances are correct, but a file of the same size can represent the front better: C, CD, CK and CDK of DTLZ1_4, DTLZ1_5 and DTLZ3_5; C, CD and CK of DTLZ3_4; CD and CK of WFG1. For example, `dtlz3_5_c_12D` has only 13 distinct values of f5. Each of them now has an indicator reference with as many vectors as the stored file. For IGD and IGD+, use it instead of `reference_front`.

- The positions are chosen by farthest-point sampling. There are at least 260000 candidates on the front. The selection starts with the best and the worst value of each objective, and each new point is the farthest from those already chosen.
- The public wrapper evaluates each position, with the distance variables at their optimum. The vectors are distinct and mutually nondominated in double precision, and attain the ideal and the nadir of the front.
- `verification/COVERAGE` has the programs that build them (`coverage.py select`, `realise.m`), compare them with the stored files (`coverage.py compare`) and check them (`coverage.py check`). The `reference_front` files are unchanged.

## Indicator references of DTLZ4 and DTLZ4n2

The stored references of the 13 instances of DTLZ4 and DTLZ4n2 are correct but unsuited to distance indicators: with α = 100 the positions enter as x^100, so a sample taken uniformly in x lies almost entirely on the edges of the front (97% of the 22651 vectors of `dtlz4_c_12D` have a component below 1e-8, and the sample leaves holes of radius 0.41 on the unit octant), and many distinct efficient vectors become equal or dominated when compared in double precision (`front_points_nondominated_double`). An IGD against them measures mainly the coverage of the edges.
- Continuous positions (C, CD, CK, CDK): the front lies on the unit sphere (sum f² = 1 at g = 0, and such vectors are mutually nondominated). The indicator reference samples the continuous positions uniformly in angle, spacing π/100 on the octant (`dtlz4_c_12D`, 1667 vectors, holes of radius 0.022) and π/400 along curves (one continuous position), with every level of the finite positions and the distance variables at their optimum. Each vector is evaluated by the public wrapper; the vectors that are distinct and nondominated in double are kept. `verification/INDICATOR/build_indicator.m` rebuilds them.
- Finite domains (D, K, DK): the indicator reference is the distinct, nondominated-in-double part of the stored front (7 of 73 vectors for DTLZ4, 27 of 151 for DTLZ4n2); every stored vector is within 1e-8 of one of them (7.1e-13 in DTLZ4, 8.5e-9 in DTLZ4n2).
- `verification/INDICATOR/check_indicator.py` checks every file: on the sphere within 1e-12, mutually nondominated, consistent with the stored front (no domination by more than 1e-12 either way), and equal to the rebuild. The `reference_front` files and their certification are unchanged.

## Verification

All 237 instances were validated with the available generation certificates. They check, for every stored vector, the reproduction by its wrapper, a sampling test with reserved points and the exclusion of the box centre from the front.

Independent verification scripts, which rely only on the public wrappers and the stored fronts, are provided for WFG2–WFG9 (56 instances; `independent_verification = public`), and for the indicator references of DTLZ4 and DTLZ4n2 (`verification/INDICATOR`, 2.0.1). `verification/COVERAGE` (2.1.0) checks the coverage of the samples, the other indicator references and `front_hypervolume`. A cross-check covers all 35 problems (`verification/CROSS`): every point of the D, K, DK, CD, CK and CDK instances of a problem is admissible in its C instance, so no point of the C reference may be dominated by them. For the six numerical WFG8 and WFG9 references they are regression checks, not certificates. The references of the other 181 instances (`generator_only`) rest on the certificates of the generators, which are not part of this release.

Run the scripts with:

```
bash verification/run_verification.sh [log dir]
```

This requires Octave, Python 3, numpy, scipy and mpmath, and moocore for COVERAGE. Every script must exit with 0. The runner prints a summary line and exits with 1 if any script fails. Without a log dir, the logs go to a new temporary folder whose path is printed (since 2.0.1; before, the default overwrote `verification/logs/`). A second argument selects families, for example `bash verification/run_verification.sh /tmp/logs "WFG2 INDICATOR"`.

The logs of the validation of release 2.0.0 are in `verification/logs/`; those of the checks added in 2.0.1 are in `verification/logs/2.0.1/`, those of the changes of 2.0.2 in `verification/logs/2.0.2/`, and those of the complete validation of 2.1.0 in `verification/logs/2.1.0/`. The logs of earlier releases describe the positions of 2.0.x.
