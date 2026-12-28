# How to present results

For authors who use the suite in an article. Three rules matter most: keep the three groups below apart, name the release, and do not mix releases.

## 1. Three groups of instances

| group | instances | indicators | how to present |
|---|---|---|---|
| A. Optimum inside the box, known front | 173 | IGD+, IGD, hypervolume | main results |
| B. Optimum on the bound of the box, known front | 54 | IGD+, IGD, hypervolume | separate table or figure, never averaged with A |
| C. Provisional reference | 10 | hypervolume only | separate table or figure |

- **Group B:** ZDT1, ZDT2, ZDT3, ZDT6, DTLZ5, DTLZ5n2, DTLZ6 and DTLZ6n2, in all patterns. Every distance variable is optimal at its lower bound. A solver that projects or samples points onto the bounds can reach the front without a search. These 54 instances do not show, by themselves, that a solver is good.
- **Group C:** Kursawe C, CD, CK and CDK; WFG8 and WFG9 CD, CK and CDK. The reference is not guaranteed to be optimal nor complete, so an IGD, an IGD+ or a hypervolume gap to it has no clear meaning.
- **Group A:** the other 173 instances.

## 2. Indicators

- **Reference file.** Use `indicator_reference` of `catalogue.csv` when it is not empty (30 instances of DTLZ4, DTLZ4n2, DTLZ1_4, DTLZ1_5, DTLZ3_4, DTLZ3_5 and WFG1), and `reference_front` otherwise. Do not filter it by dominance in double precision.
- **Normalisation.** In groups A and B, scale each objective with `front_ideal` and `front_nadir` of `catalogue.csv`, the ideal and the nadir of the true front. The minimum and the maximum of a sample can fall short of them (in 18 instances, by up to 0.7% of the range). In group C use bounds chosen once and equal for all solvers, and state them.
- **Hypervolume.** State the reference point and use the same one for all solvers. `run_example.m` uses 1.1 in every normalised objective.
- **Hypervolume ratio (groups A and B).** Divide by `front_hypervolume` of `catalogue.csv`, the hypervolume of the true front for that normalisation and the reference point 1.1. Do not divide by the hypervolume of a reference file. When the reference is a sample, a good solver can have more hypervolume than the file, and the ratio would exceed 1. The values have five decimals; the numerical ones are accurate to about 5e-5.
- **IGD+ and IGD.** A reference marked `sample` is a finite sample of a continuous front. Do not interpret differences that are smaller than the spacing of the sample.

## 3. Averages

Instances of the same base problem are not independent: the patterns share the same functions, and K and D even share the front. Average first within each base problem, then over the base problems. Give also the results by pattern, because they answer a different question: which variable types the solver handles well.

## 4. What to state

- the release (2.1.0) and its DOI, and the list of instances, or the rule that selected them;
- the budget in function evaluations, the starting point, the number of runs and the seeds;
- whether repeated points count as evaluations;
- how the solver receives categorical variables: as labels without order;
- the instances used to tune the solver, if any. Report results on other instances.

## 5. Do not mix releases

Results computed with 2.0.x are not comparable with those of 2.1.0 in 183 instances, and 41 reference fronts changed. Run all solvers again on the same release. Only group B returns the same values and has the same references in both.

## 6. Text that you can adapt

> We used release 2.1.0 of the MOO Benchmark Suite (doi:10.5281/zenodo.25631754). The main comparison covers the 173 instances with a known Pareto front and the optimum inside the box. The 54 instances with the optimum on the bound are reported separately. For the 10 instances with a provisional reference we report only the hypervolume. Every solver started from the point given by the suite and had a budget of [...] evaluations. IGD+ was computed on objectives normalised by the ideal and the nadir of the front.
