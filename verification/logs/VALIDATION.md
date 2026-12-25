# Validation of release 2.0.0

Environment: GNU Octave 8.4.0, Python 3.13.16, numpy 2.5.3, scipy 1.18.1, mpmath 1.4.1.

## 1. Package consistency (`check_package.log`)

All 237 catalogue rows were checked: 0 failures. For each row:
- the wrapper and the reference front exist;
- the wrapper's name, dimension, number of objectives, variable types and cardinalities agree with the catalogue;
- F(x0) is finite;
- each front is a finite array with `front_points` lines.

## 2. Certificate checks (`certificates/`)

The checks of the generation certificates were run again on the final files of the 14 folders, 237 instances: 0 failures and 0 duplicated fingerprints. Every value (centre exclusion, reproduction of the stored vectors, sampling test, x0, dimension) is identical to the catalogue. These checks read the private generation data and cannot be run from this release.

Reproduction tolerance: 1e-12, and 1e-11 for WFG9 (conditioning of the original formulation).

## 3. Independent verification (`public/`, `bash verification/run_verification.sh`)

These are 24 scripts for WFG2–WFG9 and one cross-check of all 35 problems (`CROSS_check_c`), 25 in total. They read only the public wrappers, the stored fronts and the catalogue. All exit with 0. They ran in three batches (WFG2–WFG7, WFG8–WFG9 and CROSS), each closing with its RESULT line in `public/summary.txt`.

| family | finite patterns (D, K, DK) | continuous patterns (C) and mixed patterns |
|---|---|---|
| WFG2 | brute force over all candidate vectors, identical | necessary condition and Pareto pieces |
| WFG3 | enumeration through the wrapper, identical | characterisation F₀ ∪ F₊; exact-rational tests |
| WFG4–6 | reduction checked through the wrapper; brute force over all positions, identical | points on the sphere, x in the admissible images; Halton check |
| WFG7 | σ reduction, screening and brute force, identical | octant: independent realisations; J. Madeira's scripts |
| WFG8 | G by enumeration, brute force, identical | C: octant. CD, CK, CDK: regression checks |
| WFG9 | σ_d reduction, screening, sweep, brute force; identical within 1e-11 | C: octant. CD, CK, CDK: regression checks |

**Cross-check (`CROSS_check_c`).** Every point of the D, K, DK, CD, CK and CDK instances of a problem is admissible in its C instance: same original function and box. So no point of the C reference may be dominated by a point of the other references, with a margin of 1e-9 in every objective. All objectives are compared. Result: 0 dominated points in all 35 problems. For an exact or characterised C reference this is a consistency check. For a provisional one (Kursawe, WFG8, WFG9) it is a necessary condition only.

## 4. WFG9 CD and CK: point removed before release

During validation, the regression check `WFG9_check_mixed` found one stored point of `wfg9_ck_8D` dominated by 2.8e-5, at x ≈ (0.99, 0.99). `wfg9_cd_8D` has the same reference in objective space, so the same point was removed from both, leaving 28685 points each.
- The remaining sets were checked again: mutually nondominated, certificate checks passed, regression check passed.
- No point was added.
- The search that found the point uses a fixed seed, so passing it again is weak evidence. The references stay provisional, and the catalogue keeps the `reference_warning`.

## 5. Kursawe C: reference replaced before release

The cross-check of section 3 found 245 of the 516 points of the previous provisional reference of `kursawe_c_3D` dominated by points of the other Kursawe references (margin up to 0.024 in both objectives). Example: the C instance realises F = (−17.020, −3.918) at x ≈ (−1.1228, 0, −0.5092).
- The reference was replaced by the nondominated part of the union of the C, D, CD and CDK references (K, DK and CK have the same objective vectors as D and CD). Each point was realised in the C instance and evaluated again in 60 digits: 17645 candidates, 4013 nondominated points.
- The certificate checks were run again on folder 02 (`certificates/02_BK1_Fonseca_Kursawe_MOP2.log`): reproduction 4.4e-16, sampling test 0, centre excluded.
- The final sampling test with the reserved Halton set (100000 points from index 9000000) gives 0 violations.
- The reference stays provisional, and the catalogue records a `reference_warning`.

## 6. Negative controls (`negative_controls/`)

Each verifier was given a corrupted reference: a point removed, moved off the front, or a dominated point added. All of them fail with exit code 1. In the WFG8 mixed check, only the mutual-nondominance test caught the added point; the random-search tests are weak.

The runner was also given a WFG2 front with one point missing (`runner_neg.log`): it exits with 1.

The cross-check was given the previous Kursawe C reference (516 points, `CROSS_neg_kursawe_old.log`): it finds the 245 dominated points and exits with 1.

The WFG2 control and the WFG8 mixed control were run with the release scripts. The others come from the module validations and used the same scripts. The WFG9 mixed control predates the removal of section 4.
