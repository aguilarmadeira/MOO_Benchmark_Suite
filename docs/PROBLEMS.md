# The 35 base problems

The atlas (`MOO_Benchmark_Suite_v2.1.0_atlas.pdf`, in this folder) has the definition, the fronts and the figures of each problem. This page has the summary, the cautions and the original sources.

- **n**, **M**: number of variables and of objectives. **inst.**: number of instances. Problems with two variables have no CDK, so they have six.
- **optimum**: where the Pareto optimal points are in the box of the instance. "Inside" means that every distance variable has its optimum in the interior. "On the bound" means that all of them are optimal at the lower bound.

| problem | n | M | inst. | front | optimum | difficulty | take care |
|---|---|---|---|---|---|---|---|
| ZDT1 | 30 | 2 | 7 | convex | **on the bound** | unimodal distance | report separately |
| ZDT2 | 30 | 2 | 7 | concave | **on the bound** | unimodal distance | report separately |
| ZDT3 | 30 | 2 | 7 | disconnected, 5 pieces | **on the bound** | unimodal distance | report separately |
| ZDT4 | 10 | 2 | 7 | convex | inside | multimodal distance | – |
| ZDT6 | 10 | 2 | 7 | concave | **on the bound** | biased density; steep at the optimum (exponent 0.25) | report separately; see Sensitivity below |
| DTLZ1 | 7 | 3 | 7 | linear | inside | multimodal distance | – |
| DTLZ2 | 12 | 3 | 7 | concave (sphere) | inside | unimodal distance | – |
| DTLZ3 | 12 | 3 | 7 | concave (sphere) | inside | multimodal distance | – |
| DTLZ4 | 12 | 3 | 7 | concave (sphere) | inside | biased density | use `indicator_reference` for IGD and IGD+ |
| DTLZ5 | 12 | 3 | 7 | degenerate (a curve) | **on the bound** | biased distance; steep at the optimum (exponent 0.1) | report separately; called DTLZ6 in Deb et al. (2005); see Sensitivity below |
| DTLZ6 | 22 | 3 | 7 | disconnected, 4 regions | **on the bound** | unimodal distance | report separately; called DTLZ7 in Deb et al. (2005) |
| DTLZ1_4 | 7 | 4 | 7 | linear | inside | multimodal distance | in C, CD, CK and CDK use `indicator_reference` for IGD and IGD+ |
| DTLZ1_5 | 7 | 5 | 7 | linear | inside | multimodal distance | in C, CD, CK and CDK use `indicator_reference` for IGD and IGD+ |
| DTLZ3_4 | 12 | 4 | 7 | concave (sphere) | inside | multimodal distance | in C, CD and CK use `indicator_reference` for IGD and IGD+ |
| DTLZ3_5 | 12 | 5 | 7 | concave (sphere) | inside | multimodal distance | in C, CD, CK and CDK use `indicator_reference` for IGD and IGD+ |
| DTLZ1n2 | 2 | 2 | 6 | linear | inside | multimodal distance | – |
| DTLZ2n2 | 2 | 2 | 6 | concave (circle) | inside | unimodal distance | – |
| DTLZ3n2 | 2 | 2 | 6 | concave (circle) | inside | multimodal distance | – |
| DTLZ4n2 | 2 | 2 | 6 | concave (circle) | inside | biased density | use `indicator_reference` for IGD and IGD+; the centre of the box is already close to the front |
| DTLZ5n2 | 2 | 2 | 6 | concave (circle) | **on the bound** | biased distance; steep at the optimum (exponent 0.1) | report separately; name follows DTLZ5 of this suite; see Sensitivity below |
| DTLZ6n2 | 2 | 2 | 6 | disconnected, 2 pieces | **on the bound** | unimodal distance | report separately; name follows DTLZ6 of this suite |
| BK1 | 2 | 2 | 6 | convex | one segment of optimal points, inside | quadratic, no distance variables | – |
| Fonseca | 2 | 2 | 6 | concave, convex near the ends | one segment of optimal points, inside | flat far from the optimum | – |
| MOP2 | 4 | 2 | 7 | concave, convex near the ends | one segment of optimal points, inside | flat far from the optimum | – |
| Kursawe | 3 | 2 | 7 | disconnected | several parts, inside | multimodal, non-separable | C, CD, CK and CDK: provisional reference |
| ZLT1 | 10 | 3 | 7 | convex (image of a triangle) | a triangle, inside | quadratic, very large box | the efficient set is a tiny part of the original box |
| WFG1 | 8 | 3 | 7 | convex with waves (mixed) | inside | flat regions; strong bias; very steep at the optimum (exponent 0.02) | in CD and CK use `indicator_reference` for IGD and IGD+; see Sensitivity below |
| WFG2 | 8 | 3 | 7 | convex, disconnected, 6 pieces | inside | non-separable distance | – |
| WFG3 | 8 | 3 | 7 | linear: a segment and a surface | inside | non-separable distance | has efficient points with g > 0 |
| WFG4 | 8 | 3 | 7 | concave (scaled sphere) | inside | multimodal distance | – |
| WFG5 | 8 | 3 | 7 | concave (scaled sphere) | inside | deceptive distance | – |
| WFG6 | 8 | 3 | 7 | concave (scaled sphere) | inside | non-separable | – |
| WFG7 | 8 | 3 | 7 | concave (scaled sphere) | inside | positions depend on the distances | D, K, DK: some efficient points have g > 0 |
| WFG8 | 8 | 3 | 7 | concave in C | inside; depends on the position variables | distance optimum depends on the positions | CD, CK and CDK: provisional reference; every pattern except C: front not on the sphere |
| WFG9 | 8 | 3 | 7 | concave in C | inside | deceptive, multimodal, non-separable | CD, CK and CDK: provisional reference; every pattern except C: front not on the sphere |

A front marked "concave in C" is not on the sphere in the other patterns: there the finite variables do not reach the distance optimum of the original problem at every position.

## Optimum on the bound of the box

In 8 base problems (ZDT1, ZDT2, ZDT3, ZDT6, DTLZ5, DTLZ5n2, DTLZ6 and DTLZ6n2) every distance variable is optimal at its lower bound, x_i = 0. The transformation T keeps the bounds fixed, so in the instances the optimum is also at the lower bound of a continuous variable, at the label 1 of a discrete variable, and at the label of the first grid node of a categorical variable. A solver that projects or samples points onto the bounds can therefore reach g = min g without a search. Read good results on these 54 instances with this in mind, and do not draw conclusions from them alone. In the other 27 base problems no variable has its optimum fixed at a bound.

## Names of DTLZ5 and DTLZ6

The collection follows the numbering of the CEC 2002 paper of the same authors [10], which differs from [3] from the fifth problem on. The same holds for DTLZ5n2 and DTLZ6n2. Give the name used here and the one of [3] when you report results.

| this suite | g | name in [3] |
|---|---|---|
| DTLZ5 | sum of x_i^0.1 | DTLZ6 |
| DTLZ6 | 1 + (9/k) times the sum of x_i | DTLZ7 |

The DTLZ5 of [3], with g = sum of (x_i − 0.5)², is not in the suite.

## Sensitivity at the distance optimum

In four base problems the definition makes the objectives rise steeply next to the optimum, so a very small distance to it is visible in the results. This is a property of the problems, not a rounding error of the wrappers.
- WFG1 (exponent 0.02): one distance variable at |y_i − 0.35| = 1e-15 raises every objective by 0.10 to 0.16. The wrappers treat |y_i − 0.35| ≤ 4 eps (8.9e-16) as the optimum, because 0.35 of the interval is not always a floating-point number.
- DTLZ5 and DTLZ5n2 (exponent 0.1): one distance variable at 1e-16 instead of 0 raises g by 0.025.
- ZDT6 (exponent 0.25): one distance variable at 1e-16 instead of 0 raises g by 5e-4. In DTLZ5, DTLZ5n2 and ZDT6 the optimum is the bound 0, which is represented exactly, so no tolerance is needed.

## WFG functions

The WFG2, WFG3, WFG6 and WFG9 wrappers use the `r_nonsep` index of the original AMPL models (each element compared with the next one, cyclically). Release 1.0.0 of MOO_Prob_Matlab compared each element with itself, and its WFG1 returned complex values exactly at the distance optimum. Its release 1.1.0 corrects `r_nonsep`, and its release 1.1.1 corrects WFG1 completely (1.1.0 returned real values, but off the front).

"Version 1", "MOO v1" and "v1 of the collection", in the comments of the wrappers and in the catalogue, mean release 1.0.0 of MOO_Prob_Matlab.

## Original sources

The base problems are due to their original authors. The formulations are those of the test collection of [1]; those of DTLZ1_4, DTLZ1_5, DTLZ3_4 and DTLZ3_5 are AMPL models prepared by J. F. A. Madeira in 2021 for the development of Discrete Direct Multisearch. When you use an instance, please also cite the source of its base problem:

| base problems | source |
|---|---|
| ZDT1–ZDT4, ZDT6 | [2] |
| DTLZ1–DTLZ6 | [3] |
| DTLZ1_4, DTLZ1_5, DTLZ3_4, DTLZ3_5 | [3], with 4 and 5 objectives |
| DTLZ1n2–DTLZ6n2 | [3], variants defined in [1] |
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
