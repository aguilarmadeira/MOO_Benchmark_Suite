# MOO Benchmark Suite v2.1.0

**237 mixed-variable multiobjective benchmark problems with Pareto reference sets and verification tools** (MATLAB/Octave).

35 base problems (ZDT, DTLZ and variants, BK1, Fonseca, Kursawe, MOP2, ZLT1, WFG1–WFG9), each in up to seven variable-type patterns: C, D, K, DK, CD, CK, CDK (C continuous, D ordered discrete, K categorical). 31 of them are among the 100 problems of Table 5.1 of the [direct multisearch paper](https://doi.org/10.1137/10079731X). The other four, DTLZ1_4, DTLZ1_5, DTLZ3_4 and DTLZ3_5, are DTLZ1 and DTLZ3 with 4 and 5 objectives, from AMPL models prepared in 2021 for the development of Discrete Direct Multisearch.

- **Main collection, 227 instances:** the reference is the complete Pareto front of a finite domain (105) or a sample of a front characterised by a proof (122). Use it as a true front.
- **Complementary collection, 10 instances** (Kursawe C, CD, CK, CDK; WFG8 and WFG9 CD, CK, CDK): the reference is a provisional numerical set. Do not use it as a true front.

**Results of 2.1.0 and 2.0.x must not be mixed.** The optimum moved in 183 of the 237 instances (see `CHANGELOG.md`).

## Use

```matlab
addpath(genpath('core'));       % or one pattern only: addpath('core/CD_baseline')
PB = wfg4_cd_8D();              % any name of catalogue.csv
F  = PB.func_idx(PB.x0_idx);    % column vector of PB.nobj objectives, to be minimised
```

- A **continuous** variable takes a value in `[PB.lb(i), PB.ub(i)]`. A **discrete or categorical** variable takes an integer label `1..PB.m`. `PB.var_types` gives the types and `PB.cardinality` the number of labels.
- The labels of a categorical variable have no order that a solver may use.
- `PB.x0_idx` is the starting point of the protocol.
- `run_example.m` runs a small study from start to end: fixed budget, normalisation, IGD+ and hypervolume.

## Which reference front to use

Look up the instance in `catalogue.csv`:

1. `collection_section = complementary_numerical`: no true front is available. Use only the hypervolume with a fixed reference point.
2. Otherwise, if `indicator_reference` is not empty (30 instances of DTLZ4, DTLZ4n2, DTLZ1_4, DTLZ1_5, DTLZ3_4, DTLZ3_5 and WFG1), use that file for IGD and IGD+.
3. Otherwise use `reference_front`.

Scale the objectives with `front_ideal` and `front_nadir`, the ideal and the nadir of the true front, not with the extremes of a file. For a hypervolume ratio, divide by the value of `front_hypervolume`, not by the hypervolume of a reference file: a sample has less hypervolume than the front.

In 54 instances the optimum is on the bound of the box (ZDT1, ZDT2, ZDT3, ZDT6, DTLZ5, DTLZ5n2, DTLZ6, DTLZ6n2). Report them separately: [docs/REPORTING.md](docs/REPORTING.md) explains why and how.

## Contents

| path | content |
|---|---|
| `core/<pattern>_baseline/<instance>.m` | the 237 functions, self-contained, one folder per pattern |
| `catalogue.csv` | one row per instance: types, reference files, hypervolume of the front, certification |
| `reference_fronts/<instance>_front.csv` | reference front, one objective vector per line |
| `reference_fronts/indicator/<instance>_indicator.csv` | reference for IGD and IGD+, for 30 instances: evenly spread in 24, the distinct vectors of the complete front in the other 6 (D, K and DK of DTLZ4 and DTLZ4n2) |
| `run_example.m` | minimal example |
| `docs/REPORTING.md` | how to present results in an article (one page) |
| `docs/PROBLEMS.md` | table of the 35 problems, cautions, names and original sources |
| `docs/MOO_Benchmark_Suite_v2.1.0_atlas.pdf` | atlas: definition, reference fronts and figures of every problem |
| `docs/REFERENCE_FRONTS.md` | what is known about each reference front, how it was verified, and how well the samples cover the fronts |
| `docs/POSITION_OF_THE_OPTIMUM.md` | where the optimum is, and the criteria that its position satisfies |
| `docs/RESERVED_SET.sha256` | digest of the reserved test set (see `docs/POSITION_OF_THE_OPTIMUM.md`) |
| `docs/FRONTS_AND_WFG_AUDIT.md` | proofs of the fronts; comparison of the WFG functions with the AMPL models |
| `KNOT_DISTANCES.csv` | position of the optimum in each continuous variable, and its distances to the usual grids |
| `verification/` | verification scripts and their logs |
| `CHANGELOG.md` | changes between releases |
| `LICENSE`, `LICENSE-docs`, `CITATION.cff` | licences and citation |
| `SHA256SUMS` | checksums of the files |

## Citation and licence

Cite the version that you used, as in `CITATION.cff`. DOI of all versions: [10.5281/zenodo.25631754](https://doi.org/10.5281/zenodo.25631754). Please cite also the original source of each base problem, listed in [docs/PROBLEMS.md](docs/PROBLEMS.md).

The code is under the MIT licence (`LICENSE`). The documentation and the data are under CC BY 4.0 (`LICENSE-docs`).

This collection succeeds [MOO_Prob_Matlab](https://github.com/aguilarmadeira/MOO_Prob_Matlab) (DOI [10.5281/zenodo.20783713](https://doi.org/10.5281/zenodo.20783713)), which remains available for studies of scale: a collection of problems, each with 8 scaling strategies.

J. F. A. Madeira, ISEL / IDMEC-IST, 2026.
