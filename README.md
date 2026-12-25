# MOO Benchmark Suite v2.0.2

**237 mixed-variable multiobjective benchmark problems with Pareto reference sets and verification tools** (MATLAB/Octave).

- **Main collection, 227 instances:** the reference is the complete Pareto front of a finite domain (105) or a sample of a front characterised by a proof (122). Use it as a true front (IGD, IGD+, hypervolume gap).
- **Complementary collection, 10 instances** (Kursawe C, CD, CK, CDK; WFG8 and WFG9 CD, CK, CDK): provisional numerical reference sets. Pareto efficiency and completeness are not guaranteed; do not use them as true fronts.

35 base problems of the DMS collection (ZDT, DTLZ and variants, BK1, Fonseca, Kursawe, MOP2, ZLT1, WFG1–WFG9), each in up to seven variable-type patterns: C, D, K, DK, CD, CK, CDK (C continuous, D ordered discrete, K categorical). The atlas `docs/MOO_Benchmark_Suite_v2.0.0_atlas.pdf` describes every problem, with figures of the reference fronts and a table for choosing problems.

This collection succeeds [MOO_Prob_Matlab](https://github.com/aguilarmadeira/MOO_Prob_Matlab) (all versions: DOI [10.5281/zenodo.20783713](https://doi.org/10.5281/zenodo.20783713)), which remains available for studies of scale heterogeneity: 108 problems, each with 8 scaling strategies, continuous and mixed.

## Use

```matlab
addpath(genpath('core'));       % or one pattern only: addpath('core/CD_baseline')
PB = wfg4_cd_8D();              % any name of catalogue.csv
F  = PB.func_idx(PB.x0_idx);    % column vector of PB.nobj objectives
```

- **Variables:** a continuous variable takes a value in `[PB.lb(i), PB.ub(i)]`; a discrete or categorical variable takes an integer label `1..PB.m`. `PB.var_types` gives the types and `PB.cardinality` the cardinalities.
- **Categorical variables:** the categories are the levels of an underlying numerical variable with permuted labels. For an algorithm they are nominal; the function keeps a latent numerical structure. K and D instances of a problem have the same reference front.
- **Starting point:** `PB.x0_idx` is the starting point of the protocol.
- **Example:** `run_example.m` runs a minimal study with a fixed protocol: start, budget 100(n+1), normalisation by the reference front, IGD+ and hypervolume.

Release 2.0.1 adds indicator references for DTLZ4 and DTLZ4n2, an exact hypervolume for any number of objectives in `run_example.m`, a safe default log folder for the verification runner, and corrections of the texts (names of DTLZ5 and DTLZ6, distance optimum on the bounds, comments of the wrappers, errata of the atlas). The function values and the reference fronts are unchanged; see `CHANGELOG.md`.

Release 2.0.2 changes one function, WFG1 (7 instances): a distance variable within rounding error of its optimum is taken to be at the optimum. The reference fronts are unchanged. All other instances return the same values as in 2.0.0 and 2.0.1.

Each instance is F(T(z)). F is the original problem, embedded in the wrapper. T is a coordinate-wise strictly increasing piecewise-affine bijection, built so that the centre of the box is not Pareto optimal.

## Contents

| path | content |
|---|---|
| `core/<pattern>_baseline/<instance>.m` | the 237 wrappers (self-contained), one folder per pattern: C, D, K, DK, CD, CK, CDK; the family of each instance is in the catalogue (`base`, `module`) |
| `reference_fronts/<instance>_front.csv` | reference front in objective space, one vector per line |
| `reference_fronts/indicator/<instance>_indicator.csv` | indicator reference (2.0.1) of the 13 DTLZ4 and DTLZ4n2 instances: use it for IGD, IGD+ and normalisation (below) |
| `catalogue.csv` | one row per instance: types, status of the reference, certification, verification; `indicator_reference` (2.0.1) |
| `run_example.m` | minimal example |
| `docs/` | the atlas: description of the 35 problems, figures, table for choosing problems; `FRONTS_AND_WFG_AUDIT.md` (2.0.1): proofs of the reference fronts and comparison of the WFG functions with the AMPL models |
| `verification/` | independent verification scripts (WFG2–WFG9, cross-check of the C references, indicator references) and their logs |
| `CHANGELOG.md` | changes between releases |
| `LICENSE`, `LICENSE-docs`, `CITATION.cff` | licences (MIT for the code, CC BY 4.0 for documentation and data) and citation |
| `SHA256SUMS` | checksums of every file of this release |

## Reference fronts: what is known

| `certification_class` | instances | meaning |
|---|---|---|
| `front_certified_exact` | 105 | finite domain: the file is the complete Pareto front, established by analytical reduction, exhaustive enumeration of the reduced candidates, or both |
| `front_certified_sample` | 122 | the front is characterised (proof, see `docs/FRONTS_AND_WFG_AUDIT.md`); the file is a sample of it, every point on the front |
| `reference_numerical_provisional` | 10 | numerical approximation; neither efficiency nor completeness is guaranteed |

The first two classes form the main collection (`collection_section = main`, 227 instances). The third is the complementary collection (`complementary_numerical`): Kursawe C, CD, CK and CDK, and WFG8 and WFG9 CD, CK and CDK.

`certificate_type` says how the comparisons behind a reference were made. It is independent of the class.

| `certificate_type` | instances | meaning |
|---|---|---|
| `symbolic` | 183 | nondominance follows from the structure of the family (proof) |
| `rational` | 25 | comparisons in exact rational arithmetic |
| `high_precision` | 19 | exhaustive enumeration or brute force, comparisons in 60-digit arithmetic, without rigorous control of the rounding |
| `numerical` | 10 | numerical approximation |

`front_points_nondominated_double` counts the stored vectors that remain nondominated when compared in double precision. In some families it is smaller than `front_points`, because distinct efficient vectors can be closer than double precision.

**WFG9:** the double-precision evaluation of the wrappers has errors up to 3e-12 near the optimum. This comes from the conditioning of the original formulation, not from the references, whose vectors are exact.

## How to use the references

- **Main collection.** Use the reference with IGD, IGD+ or a hypervolume gap. Where `front_file = sample`, these indicators are computed against a sample of a known front.
- **Complementary collection.** Complementary instances have provisional numerical reference sets, which are not guaranteed to be Pareto-optimal or complete. They are provided for exploratory benchmarking and may be improved in future releases.
  - Do not use them as true fronts: no IGD, IGD+ or hypervolume gap.
  - The hypervolume of a solver's own nondominated points, with a reference point fixed for all solvers, does not need the true front and remains valid.
- **Indicator references (DTLZ4, DTLZ4n2; 2.0.1).** When `indicator_reference` is not empty, compute IGD, IGD+ and the normalisation against that file instead of `reference_front`. The stored references of these 13 instances are correct but unsuited to distance indicators: with α = 100 the positions enter as x^100, so a sample taken uniformly in x lies almost entirely on the edges of the front (97% of the 22651 vectors of `dtlz4_c_12D` have a component below 1e-8, and the sample leaves holes of radius 0.41 on the unit octant), and many distinct efficient vectors become equal or dominated when compared in double precision (`front_points_nondominated_double`). An IGD against them measures mainly the coverage of the edges.
  - Continuous positions (C, CD, CK, CDK): the front lies on the unit sphere (sum f² = 1 at g = 0, and such vectors are mutually nondominated). The indicator reference samples the continuous positions uniformly in angle, spacing π/100 on the octant (`dtlz4_c_12D`, 1667 vectors, holes of radius 0.022) and π/400 along curves (one continuous position), with every level of the finite positions and the distance variables at their optimum. Each vector is evaluated by the public wrapper; the vectors that are distinct and nondominated in double are kept. `verification/INDICATOR/build_indicator.m` rebuilds them.
  - Finite domains (D, K, DK): the indicator reference is the distinct, nondominated-in-double part of the stored front (7 of 73 vectors for DTLZ4, 27 of 151 for DTLZ4n2); every stored vector is within double precision of one of them.
  - `verification/INDICATOR/check_indicator.py` checks every file: on the sphere within 1e-12, mutually nondominated, consistent with the stored front (no domination by more than 1e-12 either way), and equal to the rebuild. The `reference_front` files and their certification are unchanged.
- **`reference_warning`.** This column records corrections made to a reference before this release; the references concerned remain provisional.
  - `wfg9_ck_8D` and `wfg9_cd_8D` (same reference in objective space): a regression check found one point dominated by 2.8e-5. It was removed from both.
  - `kursawe_c_3D`: a cross-check found 245 of the 516 points of the previous reference dominated by points of the other Kursawe references, which are admissible in the C instance. The reference was replaced by the nondominated part of the union of these references.

## Verification

All 237 instances were validated with the available generation certificates. They check, for every stored vector, the reproduction by its wrapper, a sampling test with reserved points and the exclusion of the box centre from the front.

Independent verification scripts, which rely only on the public wrappers and the stored fronts, are provided for WFG2–WFG9 (56 instances; `independent_verification = public`), and for the indicator references of DTLZ4 and DTLZ4n2 (`verification/INDICATOR`, 2.0.1). A cross-check covers all 35 problems (`verification/CROSS`): every point of the D, K, DK, CD, CK and CDK instances of a problem is admissible in its C instance, so no point of the C reference may be dominated by them. For the six numerical WFG8 and WFG9 references they are regression checks, not certificates. The references of the other 181 instances (`generator_only`) rest on the certificates of the generators, which are not part of this release.

Run the scripts with:

```
bash verification/run_verification.sh [log dir]
```

This requires Octave, Python 3, numpy, scipy and mpmath. Every script must exit with 0. The runner prints a summary line and exits with 1 if any script fails. Without a log dir, the logs go to a new temporary folder whose path is printed (since 2.0.1; before, the default overwrote `verification/logs/`). A second argument selects families, for example `bash verification/run_verification.sh /tmp/logs "WFG2 INDICATOR"`.

The logs of the validation of release 2.0.0 are in `verification/logs/`; those of the checks added in 2.0.1 are in `verification/logs/2.0.1/`, and those of the changes of 2.0.2 in `verification/logs/2.0.2/`.

## Notes

- **Names of DTLZ5 and DTLZ6.** The collection follows the numbering of the CEC 2002 paper of the same authors [10], which differs from [3] from the fifth problem on. The same holds for DTLZ5n2 and DTLZ6n2. Give the name used here and the one of [3] when you report results.

  | this suite | g | name in [3] |
  |---|---|---|
  | DTLZ5 | sum of x_i^0.1 | DTLZ6 |
  | DTLZ6 | 1 + (9/k) times the sum of x_i | DTLZ7 |

  The DTLZ5 of [3], with g = sum of (x_i − 0.5)², is not in the suite.
- **Distance optimum on the lower bound.** In 8 base problems (ZDT1, ZDT2, ZDT3, ZDT6, DTLZ5, DTLZ5n2, DTLZ6 and DTLZ6n2) every distance variable is optimal at its lower bound, x_i = 0. The transformation T keeps the bounds fixed, so in the instances the optimum is also at the lower bound of a continuous variable, at the label 1 of a discrete variable, and at the label of the first grid node of a categorical variable. A solver that projects or samples points onto the bounds can therefore reach g = min g without a search. Read good results on these 54 instances with this in mind, and do not draw conclusions from them alone. In the other 27 base problems no variable has its optimum fixed at a bound.
- The WFG2, WFG3, WFG6 and WFG9 wrappers use the `r_nonsep` index of the original AMPL models (each element compared with the next one, cyclically). Release 1.0.0 of MOO_Prob_Matlab compared each element with itself, and its WFG1 returned complex values exactly at the distance optimum. Its release 1.1.0 corrects `r_nonsep`, and its release 1.1.1 corrects WFG1 completely (1.1.0 returned real values, but off the front).
- **Sensitivity at the distance optimum.** In four base problems the definition makes the objectives rise steeply next to the optimum, so a very small distance to it is visible in the results. This is a property of the problems, not a rounding error of the wrappers.
  - WFG1 (exponent 0.02): one distance variable at |y_i − 0.35| = 1e-15 raises every objective by 0.10 to 0.16. Since 2.0.2 the wrappers treat |y_i − 0.35| ≤ 4 eps (8.9e-16) as the optimum, because 0.35 of the interval is not always a floating-point number.
  - DTLZ5 and DTLZ5n2 (exponent 0.1): one distance variable at 1e-16 instead of 0 raises g by 0.025.
  - ZDT6 (exponent 0.25): one distance variable at 1e-16 instead of 0 raises g by 5e-4. In DTLZ5, DTLZ5n2 and ZDT6 the optimum is the bound 0, which is represented exactly, so no tolerance is needed.
- MOO_Prob_Matlab is a separate repository with its own releases. "Version 1", "MOO v1" and "v1 of the collection", in the comments of the wrappers, in the catalogue and in the atlas, mean its release 1.0.0.
- **Errata of the atlas.** The PDF in `docs/` is that of 2.0.0. Four statements in it are inexact:
  - Section 1, Construction: T maps a grid node to an interior distance optimum in all problems except WFG8, where that optimum depends on the position variables, and WFG9, where it is not on the grid.
  - Sections 7.2 and 7.3: the continuous fronts of Fonseca and MOP2 are concave except near their two ends. They are convex where f1 or f2 is below about 0.035 (Fonseca) and 0.082 (MOP2).
  - Section 7.3, MOP2 D, K and DK: the 69 stored vectors are all nondominated in double precision, not 59. After rounding, 59 of them are distinct.
  - Reference [1] (BK1): the source is the 1996 paper of Binh and Korn, [4] in the list below, not the one of 1997.
- Files of a published version are never modified. Corrections are released as new versions.

## Licence and citation

- **Code** (the wrappers in `core/`, `run_example.m` and the scripts in `verification/`): MIT licence, see `LICENSE`.
- **Documentation and data** (`docs/`, this README, `catalogue.csv`, `reference_fronts/`, `verification/logs/`): CC BY 4.0, see `LICENSE-docs`.
- `CITATION.cff` gives the citation of this version. DOI of all versions: [10.5281/zenodo.25631754](https://doi.org/10.5281/zenodo.25631754). The atlas in `docs/` is that of 2.0.0, unchanged since (it does not describe the indicator references; see its errata in Notes).
- The problem formulations follow the models of the DMS test collection [1]; credit for the base problems goes to their original authors (below).

The base problems are due to their original authors. The formulations are those of the test collection of [1]. When you use an instance, please also cite the source of its base problem:

| base problems | source |
|---|---|
| ZDT1–ZDT4, ZDT6 | [2] |
| DTLZ1–DTLZ6 (the collection's DTLZ5 is DTLZ6 in [3], and its DTLZ6 is DTLZ7 in [3]; see Notes) | [3] |
| DTLZ1_4, DTLZ1_5, DTLZ3_4, DTLZ3_5, DTLZ1n2–DTLZ6n2 | [3], variants defined in [1] |
| BK1 | [4], as listed in [5] |
| Fonseca | [6] |
| Kursawe | [7]; this suite uses the variant with 5 sin(x³) of [8] |
| MOP2, ZLT1 | as listed in [5] |
| WFG1–WFG9 | [5], [9] |

1. A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz and L. N. Vicente. Direct multisearch for multiobjective optimization. SIAM J. Optim. 21(3):1109–1140, 2011. doi:10.1137/10079731X
2. E. Zitzler, K. Deb and L. Thiele. Comparison of multiobjective evolutionary algorithms: empirical results. Evol. Comput. 8(2):173–195, 2000. doi:10.1162/106365600568202
3. K. Deb, L. Thiele, M. Laumanns and E. Zitzler. Scalable test problems for evolutionary multiobjective optimization. In A. Abraham, L. Jain and R. Goldberg (eds.), Evolutionary Multiobjective Optimization, Springer, 2005, pp. 105–145.
4. T. T. Binh and U. Korn. An evolution strategy for the multiobjective optimization. Proc. 2nd Int. Conf. on Genetic Algorithms (Mendel 96), Brno, 1996, pp. 23–28.
5. S. Huband, P. Hingston, L. Barone and L. While. A review of multiobjective test problems and a scalable test problem toolkit. IEEE Trans. Evol. Comput. 10(5):477–506, 2006. doi:10.1109/TEVC.2005.861417
6. C. M. Fonseca and P. J. Fleming. Multiobjective optimization and multiple constraint handling with evolutionary algorithms – Part I: a unified formulation. IEEE Trans. Syst. Man Cybern. A 28(1):26–37, 1998.
7. F. Kursawe. A variant of evolution strategies for vector optimization. Parallel Problem Solving from Nature (PPSN I), LNCS 496, Springer, 1991, pp. 193–197.
8. K. Deb. Multi-Objective Optimization Using Evolutionary Algorithms. Wiley, 2001.
9. S. Huband, L. Barone, L. While and P. Hingston. A scalable multi-objective test problem toolkit. Evolutionary Multi-Criterion Optimization (EMO 2005), LNCS 3410, Springer, 2005, pp. 280–295.
10. K. Deb, L. Thiele, M. Laumanns and E. Zitzler. Scalable multi-objective optimization test problems. Proc. 2002 Congress on Evolutionary Computation (CEC'2002), pp. 825–830, 2002.

J. F. A. Madeira, ISEL / IDMEC-IST, 2026.
