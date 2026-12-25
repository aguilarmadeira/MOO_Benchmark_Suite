# WFG3: characterisation of the three-objective front

This note proves the front used for the C, CD, CK and CDK instances of WFG3, with S = (2, 4, 6), four position variables and four distance variables.

H. Ishibuchi, H. Masuda and Y. Nojima gave an equivalent characterisation, including the nondegenerate part, in *Pareto Fronts of Many-Objective Degenerate Test Problems*, IEEE Trans. Evol. Comput. 20(5):807–813, 2016, doi:10.1109/TEVC.2015.2505784, equation (25). The proof below is a derivation in the variables of this suite and claims no novelty for the continuous case.

## 1. Reduced formulation

With y_i = z_i/(2i), let x = (y₁ + y₂)/2, t = (y₃ + y₄)/2 and s = 2t − 1, and let g be the distance function. For (x, t, g) in [0, 1]³,

    f₁ = x + g(1 + xs)
    f₂ = 2x + g(1 − 2xs)
    f₃ = 6 − 6x + g

P dominates Q when F(P) ≤ F(Q) in every objective, with < in at least one. The identity

    3f₁ + (3/2)f₂ + f₃ = 6 + (11/2)g

holds in the whole domain. Its weights are positive, so a point that dominates another has a strictly smaller g. In particular, all points with g = 0 are efficient.

## 2. Theorem

If the admissible set of (x, t, g) is the whole cube [0, 1]³, then (x, t, g) is efficient if and only if

    g = 0,   or   t = 1, x > 2/3 and g > 0.

The Pareto front is therefore the union of

    F₀ = {(x, 2x, 6 − 6x) : 0 ≤ x ≤ 1}
    F₊ = {(x + g(1 + x), 2x + g(1 − 2x), 6 − 6x + g) : 2/3 < x ≤ 1, 0 < g ≤ 1}.

The inequality x > 2/3 is strict. The edges x = 1 and g = 1 are included. The union is not closed: for g > 0, the limit x → 2/3 is dominated by a point of F₀.

### 2.1. Points with g > 0 and t < 1 are dominated

If 2xs ≤ 1, the point (x, 0, 0) dominates P = (x, t, g):

    f₁(P) − x = g(1 + xs) ≥ 0
    f₂(P) − 2x = g(1 − 2xs) ≥ 0
    f₃(P) − (6 − 6x) = g > 0

If 2xs > 1, then x > 1/2. Let ĝ = g(2xs − 1)/(2x − 1). Since s < 1, 0 < ĝ < g. The point Q = (x, 1, ĝ) keeps f₂ and satisfies

    f₁(P) − f₁(Q) = (3/2)(g − ĝ) > 0
    f₃(P) − f₃(Q) = g − ĝ > 0.

### 2.2. Points with t = 1, g > 0 and x ≤ 2/3 are dominated

Let u = max(0, x − g/6) and Q = (u, 0, 0).

- If x ≥ g/6, Q keeps f₃, lowers f₁, and f₂(P) − f₂(Q) = g(4/3 − 2x) ≥ 0.
- If x < g/6, F(Q) = (0, 0, 6), while f₃(P) > 6 and f₁(P), f₂(P) ≥ 0.

At x = 2/3, f₂ and f₃ are equal and f₁ is strictly lower, so this edge does not belong to the front.

### 2.3. Points with t = 1, g > 0 and x > 2/3 are efficient

Suppose that Q = (x′, t′, g′) dominates P = (x, 1, g). The identity of section 1 gives g′ < g. Let δ = g − g′ > 0. From f₃, x′ ≥ x − δ/6. Since t′ ≤ 1 and 0 ≤ g′ ≤ 1,

    f₂(Q) ≥ 2x′(1 − g′) + g′
          ≥ 2(x − δ/6)(1 − g′) + g′
          = f₂(P) + δ(6x + g′ − 4)/3
          > f₂(P),

because x > 2/3. This is a contradiction. ∎

## 3. A necessary condition that is not sufficient

Let α = 1 + gs. The condition x > 2/3 and α > 1 + 2g/(3x) is necessary for efficiency with g > 0, but it is not sufficient. The point (x, t, g) = (1, 9/10, 1/2) satisfies it, with α = 7/5 and F = (19/10, 17/10, 1/2). It is dominated by (1, 1, 3/10), with F = (8/5, 17/10, 3/10).

## 4. The patterns C, CD, CK and CDK

In these four patterns every (x, t, g) in [0, 1]³ is realisable, so the theorem applies and the four instances have the same front.

- **Positions.** Each of the pairs (y₁, y₂) and (y₃, y₄) contains a continuous variable, and the finite variables take the values 0 and 1. The mean of a pair therefore takes every value v in [0, 1]: use the finite value 0 if v ≤ 1/2 and 1 otherwise, and 2v minus that value for the continuous variable.
- **Distances.** g is the mean of R(a₅, a₆) and R(a₇, a₈), with R(a, b) = (a + b + 2|a − b|)/3 and a_i in [0, 1]. The finite distance variables can give a_i = 0 and a_i = 1. Since R(r, 0) = r, a pair with a continuous variable gives every r in [0, 1]. In C, CD and CK both pairs contain a continuous variable. In CDK only the second does, and the first gives at least 0 and 1. For g ≤ 1/2 take the values 0 and 2g, and for g > 1/2 take 1 and 2g − 1.

The proof does not carry over to D, K and DK, where the dominating points of section 2 may not be admissible. Those fronts come from an enumeration in exact rational arithmetic.

## 5. Checks

`verify_wfg3_characterization.py` uses only the Python standard library and exact rational arithmetic.

- 2197 triples of a rational grid: 217 satisfy the characterisation, and for each of the other 1980 an admissible point that dominates it is found.
- 6912 exact identities of the positive margin of section 2.3.
- 729 reconstructions in each of C, CD, CK and CDK (2916 in all), comparing an evaluation in the eight normalised coordinates with the reduced formula.
- 12 exact dominance checks on the edge x = 2/3, g > 0.
- The example of section 3.

These checks test the algebra at finitely many points. The proof is in section 2. They do not certify the D, K and DK fronts, the stored files or the wrappers, which are checked by the other scripts of this folder.
