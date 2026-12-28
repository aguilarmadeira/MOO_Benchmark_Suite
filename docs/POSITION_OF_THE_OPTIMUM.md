# Position of the optimum

Each instance is F(T(z)). F is the original problem, embedded in the wrapper. T is a coordinate-wise strictly increasing piecewise-affine bijection, built so that the centre of the box is not Pareto optimal.

T moves the optimum inside the box in 27 of the 35 base problems (183 instances, 129 variables). Up to 2.0.2 some of these positions were simple fractions of the interval: in ZLT1 all of them were multiples of 1/8, which could favour a solver that samples dyadic grids. Since 2.1.0 the positions of all 27 problems follow one deterministic rule. It is the same for every problem and uses no information about any solver. They were checked to satisfy the following:

- all are in [0.2, 0.8] of the interval of the variable, and none is closer than 0.0098 to the centre or than 0.0036 to a fraction with denominator up to 6;
- none is a point of the grids below, and the mean distance to the nearest grid point is close to that of uniform random points (0.250 cells);
- an admissible point dominates the centre of the box in all 237 instances. The smallest gain, the relative decrease of an objective, is 0.6%.

| grid | 1/64 | 1/128 | 1/256 | 1/1024 | 1/100 | 1/81 | 1/243 |
|---|---|---|---|---|---|---|---|
| mean distance (cells) | 0.235 | 0.257 | 0.257 | 0.249 | 0.242 | 0.275 | 0.259 |

- **What the position is.** In ZDT4, DTLZ1–DTLZ4 and their variants, and WFG1–WFG7 it is the position of the optimum of each distance variable. In BK1, Fonseca, Kursawe and MOP2 it is the position of one Pareto optimal point, the centre of the original box. In ZLT1 it is that of the value 0 in x4, ..., x10, and of the middle of the efficient interval [0, 1] in x1, x2 and x3. In WFG8 and WFG9 it is that of y_i = 0.35, which is the distance optimum only for the last variable of WFG9; that of the others follows from the definition of the problem.
- **Discrete and categorical variables.** The levels are fixed, so the optimum has to be at one of them: the admissible level nearest to the position, never the middle one nor an end. A level such as 1/4 can coincide with a point of a dyadic grid, but the solver chooses among the levels and not in the interval.
- `KNOT_DISTANCES.csv` gives the position in each continuous variable and its distances. The four patterns with continuous variables use the same positions.
- Other positions of the same problems are kept as a reserved test set, not published. `docs/RESERVED_SET.sha256` is the SHA-256 digest of the file with that set, so that it can be shown later that the set did not change.
- The other 8 base problems (54 instances) have the optimum on the bound of the box. T keeps the bounds fixed and cannot move it: see [PROBLEMS.md](PROBLEMS.md), and report these instances separately.
- **Results computed with 2.0.x are not comparable** with those of 2.1.0 in the 183 instances. The other 54 return the same values.

## Reference fronts that changed

In 196 instances the front does not depend on the position, and the reference is the one of 2.0.x. In the other 41 the finite variables reach other values of the original problem, so the reference was computed again (Kursawe C: improved with the new references):

| base problem | patterns | vectors in 2.0.x | vectors in 2.1.0 |
|---|---|---|---|
| BK1 | D, K, DK | 368 | 276 |
| BK1 | CD, CK | 597 | 597 |
| Fonseca | D, K, DK | 245 | 189 |
| Fonseca | CD, CK | 594 | 597 |
| Kursawe | C | 4013 | 5370 |
| Kursawe | D, K, DK | 12 | 27 |
| Kursawe | CD, CK | 4788 | 2093 |
| Kursawe | CDK | 12329 | 2119 |
| MOP2 | D, K, DK | 69 | 32 |
| MOP2 | CD, CK | 597 | 598 |
| MOP2 | CDK | 599 | 605 |
| WFG3 | D, K, DK | 2100 | 10407 |
| WFG7 | D, K, DK | 28361 | 28231 |
| WFG8 | D, K, DK | 465 | 485 |
| WFG8 | CD, CK | 46858 | 40052 |
| WFG8 | CDK | 37451 | 46276 |
| WFG9 | D, K, DK | 99211 | 91868 |
| WFG9 | CD, CK | 28685 | 28749 |
| WFG9 | CDK | 27703 | 27670 |
