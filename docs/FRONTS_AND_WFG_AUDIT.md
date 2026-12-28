# Pareto fronts of the base problems: proofs, certificates and WFG audit

This note gives the argument behind each reference front of the main collection, says what is proved and what is computed, and reports the comparison of the WFG functions with the AMPL models of the DMS test collection. The catalogue gives the status of each instance.

## 1. Conventions

- All objectives are minimised. P dominates Q when F(P) ≤ F(Q) in every objective and F(P) < F(Q) in at least one.
- The numbers of vectors are those of release 2.1.0.
- An instance is F(T(z)), where T is a bijection of the box that acts coordinate by coordinate. The front is an object of the objective space, so it depends only on the admissible values of x = T(z). In pattern C every value of the box is admissible, so the front is that of the original problem. In D, K and DK each coordinate takes a finite set of values. In CD, CK and CDK both kinds occur.
- D, K and DK have the same admissible values and the same front. The same holds for CD and CK.
- In every problem with separate position and distance variables, except WFG8 and WFG9, the optimum x* of the distance variables is admissible in all instances.
- For the WFG problems, y_i = z_i/(2i), S = (2, 4, 6), four position variables z₁..z₄ and four distance variables z₅..z₈.

**Types of certificate.** *Complete* fronts (`front_file = complete`) contain every efficient vector of a finite domain. *Samples* (`front_file = sample`) contain points of a front described by one of the propositions below. Equal vectors are merged. Unless stated otherwise, values are computed with 60 digits and rounded to double precision.

## 2. ZDT

For fixed x₁, f₂ is strictly increasing in g on the domain (for ZDT1, ZDT3 and ZDT4, ∂f₂/∂g = 1 − ½√(x₁/g) > 0, because x₁ ≤ 1 ≤ g; for ZDT2 and ZDT6, ∂f₂/∂g = 1 + f₁²/g² > 0). A point with g > 1 is therefore dominated by the point with the same x₁ and g = 1, so the front lies in the slice g = 1.

- **ZDT1, ZDT4:** f₂ = 1 − √f₁. **ZDT2, ZDT6:** f₂ = 1 − f₁². In both cases f₂ decreases strictly with f₁, so every point of the slice is efficient.
- **ZDT3:** f₂ = h(x₁) = 1 − √x₁ − x₁ sin(10πx₁). A value x₁ is efficient if and only if h(u) > h(x₁) for every admissible u < x₁. On [0, 1] it is enough to compare with 0 and with the local minima of h below x₁. There are five, near 0.0830, 0.2578, 0.4539, 0.6525 and 0.8518, and the front has five pieces. The list of local minima is complete by a Lipschitz argument with bounds evaluated in high precision, not in interval arithmetic.
- **Finite x₁ in ZDT3:** efficiency is relative to the admissible values. A grid point dominated in the continuous problem can be efficient when its dominators are not on the grid. These fronts come from full enumeration.

## 3. DTLZ

**DTLZ1 to DTLZ4 and their variants with 2, 4 and 5 objectives.** F = (1 + g) p(x), where p depends only on the position variables, p ≥ 0 and p ≠ 0. A point with g > 0 is dominated by the point with the same positions and g = 0. In g = 0:

- DTLZ1 type: Σ f = 1/2. Two distinct vectors with the same sum do not dominate each other.
- Sphere type (DTLZ2, 3, 4): Σ f² = 1 with f ≥ 0. If u ≤ v, u ≠ v and u ≥ 0, then |u| < |v|, so two distinct vectors of the sphere do not dominate each other.

So the front is the image of all admissible positions. In the finite instances with grids of m values its size is c_M = 1 + (m − 1) c_{M−1}, c₂ = m, because the poles merge. DTLZ4 uses the canonical form, with x^100 only in the positions. Many of its distinct vectors cannot be told apart in double precision, so it was computed with 420 digits.

**DTLZ5 (DTLZ6 in Deb et al. 2005).** Let θ₂ be the second angle and s = g/(1 + g). The angle stays in π/4 ± sπ/4, so (1 + g) min(cos θ₂, sin θ₂) ≥ cos(π(1 + s)/4)/(1 − s). The function √2 cos(π(1 + s)/4) − (1 − s) is concave on [0, 1] and zero at both ends, so it is positive inside, and the left-hand side exceeds 1/√2 for every g > 0. Hence a point with g > 0 is dominated by the point with the same x₁ and g = 0. In g = 0, θ₂ = π/4 and x₂ has no effect: the front is the curve f₁ = f₂, Σ f² = 1. DTLZ5n2 has the quarter of circle f₁² + f₂² = 1.

**DTLZ6 (DTLZ7 in Deb et al. 2005) and DTLZ6n2.** f_M = M(1 + g) − Σ φ(x_i), with φ(t) = t(1 + sin 3πt), increases with g, so the front lies in g = 1. There, (x₁, ..., x_{M−1}) is efficient if and only if each x_i is efficient for the one-variable problem (min t, max φ(t)).

- If some x_i is not, replacing it by its dominator gives a dominating point.
- Conversely, suppose that every x_i is efficient and that Q with positions t dominates. Then t_i ≤ x_i for all i. Efficiency gives φ(t_i) < φ(x_i) whenever t_i < x_i, and Σ φ(t_i) ≥ Σ φ(x_i) then forces t = x.

On [0, 1] the efficient set is [0, 0.2514] ∪ (0.6316, 0.8594] in each position, which gives four regions for M = 3.

## 4. BK1, Fonseca and MOP2

f_j = ψ(s_j), s_j = |x − c_j|², with ψ strictly increasing. Dominance is decided on (s₁, s₂), and the exponential never enters.

- **C:** the Pareto set is the segment [c₁, c₂].
- **Finite domains:** all points are enumerated in exact rational arithmetic. The three fronts have 276, 189 and 32 vectors.
- **Mixed patterns:** for fixed values of the finite coordinates, the efficient continuous part is the segment between the continuous coordinates of c₁ and c₂. Each choice gives a curve s₁ = A + t²L, s₂ = B + (1 − t)²L. Every stored point is certified nondominated by all points of all curves, in exact arithmetic.

The continuous fronts of Fonseca and MOP2 are concave except near their two ends.

## 5. ZLT1

f_j = |x − e_j|², j = 1, 2, 3.

- A point with x_i ≠ 0 for some i > 3 is dominated by the point with x_i = 0, because every f_j decreases by x_i².
- A coordinate i ≤ 3 outside [0, 1] can be projected onto [0, 1], which brings the point closer to e₁, e₂ and e₃.
- **C:** the Pareto set is the triangle with vertices e₁, e₂, e₃.
- **Finite domains:** exact enumeration of the reduced candidates, in rational arithmetic; 31 vectors.
- **Mixed patterns:** for fixed finite positions the efficient continuous part is the simplex S of the projections of e₁, e₂, e₃. Whether a point is dominated by the surface of another choice is a minimax of three quadratics of equal curvature over S. Its minimiser belongs to a finite set of rational points, so every stored point is certified exactly.

## 6. Kursawe

- **Finite domains:** exhaustive enumeration with 60 digits; 27 vectors.
- **C, CD, CK, CDK:** there is no characterisation of the front here. The references are numerical and belong to the complementary collection.

## 7. WFG1

With c(x₁) = 1 − cos(πx₁/2) and θ = πx₂/2, f = g(1, 1, 1) + S·h, where h₁ = c(1 − cos θ), h₂ = c(1 − sin θ) and h₃ = 1 − x₁ + sin(10πx₁)/(10π).

**Proposition.** The Pareto set is {z : z_i = 0.7 i for i = 5..8}, with free positions.

*Proof.*

1. The positions do not enter g, and g = 0 if and only if y_i = 0.35 for the four distance variables. For fixed positions, f = g(1, 1, 1) + S·h, so a point with g > 0 is strictly dominated.
2. In g = 0 write (h₁, h₂) = c(x₁) u(θ), with u(θ) = (1 − cos θ, 1 − sin θ). The points u(θ) satisfy |u − e| = 1, with e = (1, 1). Take P = (x₁, θ) and Q = (x₁′, θ′).
   - If x₁ = x₁′, h₁ increases and h₂ decreases with θ, so P and Q do not dominate each other.
   - If x₁ > x₁′, then h₃(x₁) < h₃(x₁′), because h₃′ = −1 + cos(10πx₁) ≤ 0 with equality only at isolated points. So Q does not dominate P. If P dominated Q, then c u(θ) ≤ c′ u(θ′) with c > c′. For c′ = 0 this requires u(θ) = 0, which is impossible. For c′ > 0, let r = c′/c < 1 and v = r u(θ′). Then |v − e|² = r² + 2(1 − r)² + 2r(1 − r)(cos θ′ + sin θ′) ≥ 1 + (1 − r)² > 1. But u(θ) ≤ v ≤ e gives |e − v| ≤ |e − u(θ)| = 1, a contradiction. ∎

Two points of the Pareto set have the same vector if and only if they agree in (x₁, x₂) or both have x₁ = 0. The finite fronts have m⁴ − m² + 1 = 28393 vectors (m = 13).

## 8. WFG2

Here x₁ = (y₁ + y₂)/2, x₂ = (y₃ + y₄)/2, g is the mean of R(a₅, a₆) and R(a₇, a₈) with R(a, b) = (a + b + 2|a − b|)/3, h₁ and h₂ are those of WFG1, and h₃ = 1 − x₁ cos²(5πx₁).

**Proposition.** No point with g > 0 is efficient. A point (x₁, x₂) with g = 0 is efficient if and only if h₃(u) > h₃(x₁) for every admissible u < x₁.

*Proof.* R(a, b) ≥ (a + b)/3, so g = 0 only at the distance optimum, and points with g > 0 are dominated as in WFG1. In g = 0:

- By step 2 of WFG1, which uses only h₁ and h₂, a point with a larger x₁ never dominates one with a smaller x₁. Points with the same x₁ do not dominate each other.
- If u < x₁ and h₃(u) ≤ h₃(x₁), then (u, x₂) dominates (x₁, x₂): c(u) < c(x₁), and u(θ) is never zero. The point (u, x₂) is admissible because x₁ and x₂ depend on different variables.
- If h₃(u) > h₃(x₁) for every admissible u < x₁, no point dominates in f₃. ∎

**C, CD, CK, CDK.** x₁ covers [0, 1] and the front has six pieces:

[0, 0.04159] ∪ (0.12969, 0.20959] ∪ (0.35493, 0.40499] ∪ (0.56405, 0.60336] ∪ (0.76910, 0.80252] ∪ (0.97244, 1].

The five local minima of h₃ and the ends of the pieces are certified in interval arithmetic. The pieces are open on the left, so the front is not closed.

**D, K, DK.** Eight values x₁ > 0 are efficient, each with 25 values of x₂, plus the point (0, 0, 6): 201 vectors.

## 9. WFG3

Let x = x₁, t = (y₃ + y₄)/2 and s = 2t − 1. Then f₁ = x + g(1 + xs), f₂ = 2x + g(1 − 2xs), f₃ = 6 − 6x + g.

**Theorem** (equivalent to Ishibuchi, Masuda and Nojima, IEEE Trans. Evol. Comput. 20(5):807–813, 2016). When (x, t, g) covers [0, 1]³, a point is efficient if and only if g = 0, or t = 1, x > 2/3 and g > 0.

*Proof.* The identity 3f₁ + (3/2)f₂ + f₃ = 6 + (11/2)g has positive weights, so a dominating point always has a smaller g. Hence all points with g = 0 are efficient. Now let g > 0 at P = (x, t, g).

1. *t < 1.* If 2xs ≤ 1, (x, 0, 0) dominates P. If 2xs > 1, (x, 1, ĝ) with ĝ = g(2xs − 1)/(2x − 1) < g keeps f₂ and lowers f₁ and f₃.
2. *t = 1, x ≤ 2/3.* The point with g = 0 and first coordinate max(0, x − g/6) dominates P.
3. *t = 1, x > 2/3.* Suppose that Q = (x′, t′, g′) dominates P, and let δ = g − g′ > 0. From f₃, x′ ≥ x − δ/6. Then f₂(Q) ≥ 2x′(1 − g′) + g′ ≥ f₂(P) + δ(6x + g′ − 4)/3 > f₂(P), a contradiction. ∎

In C, CD, CK and CDK every (x, t, g) in [0, 1]³ is realisable, so the four instances have the same front. In D, K and DK the 698125 admissible triples are filtered in exact arithmetic: 10407 vectors. `verification/WFG3/WFG3_characterization.md` gives more detail.

## 10. WFG4, WFG5, WFG6

The shape is concave: h = (sin a sin b, sin a cos b, cos a), with a = πx₁/2 and b = πx₂/2, and f = g(1, 1, 1) + S·h.

**Proposition.** In every pattern the front is the image, in g = 0, of all admissible positions.

*Proof.* The positions do not enter g, the distances do not enter x, and g = 0 only at y_i = 0.35 for the four distance variables. For fixed positions, f = g(1, 1, 1) + S·h, so points with g > 0 are strictly dominated. In g = 0, f/S lies on the unit sphere with nonnegative components, where distinct vectors do not dominate each other (section 3). ∎

The finite fronts have 6084 (WFG4), 2601 (WFG5) and 1261 (WFG6) vectors. The mixed fronts of WFG4 and WFG5 do not cover the whole octant, because the transformed values of the finite positions are bounded away from 0 and, in WFG5, also from 1.

## 11. WFG7

The exponent of each position depends on the variables that follow it, distances included.

**C, CD, CK, CDK.** The front is the whole octant g = 0.

*Proof.* With the distances at their optimum, every (x₁, x₂) in [0, 1]² is realisable: the positions are set from z₄ back to z₁, and each pair of positions has a continuous variable. So a point with g > 0 is dominated by the point with the same x and g = 0. In g = 0 the argument of the sphere applies. ∎

**D, K, DK.** This argument fails, because the transformed values of the finite positions change with the distances. The front has 28231 vectors, 174 of them with g > 0.

- The distances enter x only through σ = y₅ + y₆ + y₇ + y₈. For fixed positions and σ, the combination with the smallest g dominates the others. This leaves 5172 classes.
- All positions with g = 0 are efficient. A candidate is discarded when a point of that set dominates it with a margin above 1e-9.
- The 16458 surviving candidates with g > 0 are compared by brute force. Comparisons closer than 1e-9 are decided with 60 digits.

## 12. WFG8

The distances depend on the variables that precede them. The positions do not depend on the distances, and g depends on the positions only through σ = y₁ + y₂ + y₃ + y₄ = 2(x₁ + x₂). So the front is the nondominated part of {S·h(x) + G(σ)(1, 1, 1)}, where G(σ) is the smallest g for that sum.

- **C:** y_i = 0.35^{1/e(u_i)}, set from y₅ to y₈, gives g = 0 for any positions. So G = 0, and the front is the whole octant.
- **D, K, DK:** σ takes 49 values and G is found by enumeration. G is never zero. The front has 485 vectors, all with g > 0.
- **CD, CK, CDK:** G was computed numerically, without a certificate. These references are in the complementary collection.

## 13. WFG9

g depends only on the distances, and g = 0 at a single vector, y₅..y₈ ≈ (0.1250, 0.1660, 0.2260, 0.35).

- **C:** with the distances at that vector, every (x₁, x₂) in [0, 1]² is realisable by setting the positions from z₄ back to z₁. As in WFG7, the front is the whole octant.
- **D, K, DK:** that vector is not on the grid, so no point has g = 0. The reduction to classes of σ = y₅ + ... + y₈ is that of WFG7, with 7860 classes. The class with the smallest g (0.006654) takes the place of g = 0. The front has 91868 vectors.
- **CD, CK, CDK:** numerical references, in the complementary collection.

The double-precision evaluation of the wrappers has errors up to 3e-12 near the optimum. They come from the conditioning of the formulation.

## 14. Comparison of the WFG functions with the AMPL models

The functions of release 1.0.0 of MOO_Prob_Matlab and those of this suite were compared with an independent translation of the AMPL models, evaluated with 50 digits, at 2042 points: 2000 Halton points, two vertices, the centre, and 39 points at or near the transitions of the transformations. The table was computed in December 2026 with Octave. The error is max_j |f_j − f_j^ref| / max(1, |f_j^ref|). An error above 1e-12 counts as a difference.

| problem | MOO_Prob_Matlab 1.0.0 | this suite | remark on 1.0.0 |
|---|---|---|---|
| WFG1, points with abs(y_i − 0.35) > 1e-9 | 1.7e-15 | 1.6e-15 | correct |
| WFG1, distance optimum (3 points) | 0.48, complex values | 0 | see below |
| WFG2 | up to 0.59, 2000 points differ | 3.9e-15 | index of `r_nonsep` |
| WFG3 | up to 0.50, 2000 points differ | 4.4e-16 | index of `r_nonsep` |
| WFG4 | 1.3e-14 | 1.4e-14 | correct |
| WFG5 | 3.0e-13 | 3.0e-13 | correct |
| WFG6 | up to 4.98, 2000 points differ | 1.3e-15 | index of `r_nonsep` |
| WFG7 | 4.6e-15 | 4.6e-15 | correct |
| WFG8 | 3.0e-15 | 3.0e-15 | correct |
| WFG9 | up to 4.80, 2039 points differ | 3.4e-13 | index of `r_nonsep` |

- **Index of `r_nonsep`.** The AMPL models compare each element with the ones that follow it, cyclically. Release 1.0.0 shifted the index by one position, so in the pairs each element was compared with itself. Release 1.1.0 corrects this.
- **WFG1 at the distance optimum.** The last transformation is t^0.02, so a rounding error of 1e-17 in t changes f by about 0.4, and a negative one gives complex values. This suite computes |y − 0.35| from z, which is exactly 0 at z_i = 0.35·2i as computed in double precision. Since release 2.0.2 it also takes t = 0 when |y_i − 0.35| ≤ 4 eps (8.9e-16), so the values of z next to that one reach the front too. At these points it returns the values of the optimum, for example (0, 0, 6) when the positions are 0. Release 1.1.0 of MOO_Prob_Matlab no longer returned complex values, but a rounding error of 1e-17 to 1e-16 remained in t: with the positions at 0 it returned (0.11, 0.11, 6.11). Its release 1.1.1 uses the same tolerance of 4 eps and returns the values of the optimum. The reference at these three points is the value at y_i = 0.35 exactly.
- **WFG1 very close to the optimum.** At the other six points, with |y_i − 0.35| = 1e-9, the rounding in |y_i − 0.35| changes f by up to 4e-10 in both implementations.
- The same evaluation from z is used in WFG2 to WFG7. For z₆ no double z gives y = 0.35 exactly.
- The errors of 1e-14 to 1e-13 are the conditioning of the formulas and appear in both implementations.

## 15. What is proved and what is computed

| statement | basis |
|---|---|
| Fronts described in sections 2 to 13, outside the complementary collection | proof |
| Completeness of the finite fronts of BK1, Fonseca, MOP2, ZLT1 and WFG3 | exact rational arithmetic |
| Values, merging of equal vectors and close comparisons in the other finite fronts | 60 digits (420 for DTLZ4), without rigorous control of the rounding |
| Local minima in ZDT3 and DTLZ6 | Lipschitz bounds evaluated in high precision |
| Local minima and ends of the pieces in WFG2 | interval arithmetic |
| Kursawe, WFG8 and WFG9 in the complementary collection | numerical approximation, no proof |

The scripts in `verification/` check the fronts of WFG2 to WFG9 with the public wrappers alone.
