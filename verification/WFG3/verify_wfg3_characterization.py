#!/usr/bin/env python3
"""Independent, exact-rational regression tests for the WFG3 reduced-front proof.

Python standard library only. Does not import the generator or the suite.
No random choices. Runs in exact fractions.Fraction arithmetic.

Scope: the mathematical model with (x,t,g) in [0,1]^3 and S=(2,4,6),
and realizability using the C/CD/CK/CDK type patterns and semantic finite
levels containing endpoints (positions) and endpoints + 7/20 (distances).
It does NOT certify MATLAB/Octave wrappers, label decoding, stored CSVs,
or the finite D/K/DK Pareto fronts. Those require separate validation.

The proof, not these finitely many tests, establishes nondominance over
all real admissible points. See WFG3_characterization.md.
"""
import sys
if sys.flags.optimize:
    raise SystemExit("Run without -O: the regression checks use assertions.")

from fractions import Fraction as Q
from itertools import product

ZERO, ONE, TWO_THIRDS = Q(0), Q(1), Q(2, 3)
PATTERNS = {'C':'CCCCCCCC', 'CD':'CDCDCDCD',
            'CK':'CKCKCKCK', 'CDK':'CKDCDKCK'}


def objectives(x: Q, t: Q, g: Q) -> tuple[Q, Q, Q]:
    s = 2*t - 1
    return (x + g*(1+x*s), 2*x + g*(1-2*x*s), 6-6*x+g)


def strictly_dominates(a, b) -> bool:
    """Pareto dominance: all components <= and at least one <."""
    return all(ai <= bi for ai, bi in zip(a,b)) and any(ai < bi for ai, bi in zip(a,b))


def is_pareto_reduced(x: Q, t: Q, g: Q) -> bool:
    return g == 0 or (t == 1 and x > TWO_THIRDS)


def dominator(x: Q, t: Q, g: Q):
    """Return a feasible exact witness for every point outside the claimed set."""
    if is_pareto_reduced(x,t,g):
        return None
    if t < 1:
        h = 2*x*(2*t-1)
        if h <= 1:
            return (x, ZERO, ZERO)
        # h>1 implies x>1/2, making the denominator strictly positive.
        g1 = g*(h-1)/(2*x-1)
        assert 0 < g1 < g
        return (x, ONE, g1)
    return (max(ZERO,x-g/6), ZERO, ZERO)


def check_dominators(denominator: int = 12):
    vals = [Q(k,denominator) for k in range(denominator+1)]
    pareto_count = dominated_count = 0
    for x,t,g in product(vals,repeat=3):
        f = objectives(x,t,g)
        assert 3*f[0] + Q(3,2)*f[1] + f[2] == 6+Q(11,2)*g
        witness = dominator(x,t,g)
        if witness is None:
            pareto_count += 1
        else:
            assert all(0 <= q <= 1 for q in witness)
            assert strictly_dominates(objectives(*witness),f), (x,t,g,witness)
            dominated_count += 1
    return len(vals)**3, pareto_count, dominated_count


def check_sufficiency_identity(denominator: int = 24):
    count = 0
    for ix in range(1,denominator+1):
        x = TWO_THIRDS + Q(ix,3*denominator)
        for ig in range(1,denominator+1):
            g = Q(ig,denominator)
            f2 = objectives(x,ONE,g)[1]
            for ih in range(12):
                gp = g*Q(ih,12)
                delta = g-gp
                lower_x = x-delta/6
                assert 0 < lower_x <= 1
                lower_f2 = 2*lower_x*(1-gp)+gp
                margin = delta*(6*x+gp-4)/3
                assert lower_f2-f2 == margin and margin > 0
                count += 1
    return count


def s_linear(y: Q) -> Q:
    a = Q(7,20)
    return abs(y-a)/(a if y < a else 1-a)


def reduction_pair(a: Q,b: Q) -> Q:
    return (a+b+2*abs(a-b))/3


def full_objective_from_y(y):
    """Independent expression using the 8 normalized original coordinates."""
    x = (y[0]+y[1])/2
    t = (y[2]+y[3])/2
    d = [s_linear(v) for v in y[4:]]
    g = (reduction_pair(d[0],d[1])+reduction_pair(d[2],d[3]))/2
    x2 = Q(1,2)+g*(t-Q(1,2))
    return (g+2*x*x2, g+4*x*(1-x2), g+6*(1-x))


def position_pair(types: str,value: Q):
    if types == 'CC':
        return [value,value]
    assert 'C' in types
    finite_value = ZERO if value <= Q(1,2) else ONE
    continuous_value = 2*value-finite_value
    return ([continuous_value,finite_value] if types[0] == 'C'
            else [finite_value,continuous_value])


def distance_pair(types: str,r: Q):
    """Realize r with (a,b)=(r,0), choosing an endpoint when pair is finite."""
    knot = Q(7,20)
    if 'C' in types:
        c = 0 if types[0]=='C' else 1
        values = [knot,knot]
        values[c] = knot+Q(13,20)*r
        return values
    assert r in (0,1)
    return [knot,knot] if r == 0 else [ONE,knot]


def realize(pattern: str,x: Q,t: Q,g: Q):
    types = PATTERNS[pattern]
    rpair1, rpair2 = types[4:6],types[6:8]
    if 'C' in rpair1 and 'C' in rpair2:
        r1,r2 = g,g
    elif 'C' not in rpair1 and 'C' in rpair2:
        r1 = ZERO if g <= Q(1,2) else ONE
        r2 = 2*g-r1
    else:
        raise AssertionError('Unsupported pattern')
    y = position_pair(types[:2],x)+position_pair(types[2:4],t)
    y += distance_pair(rpair1,r1)+distance_pair(rpair2,r2)
    assert len(y)==8 and all(0<=v<=1 for v in y)
    for i,(typ,v) in enumerate(zip(types,y)):
        if typ!='C':
            assert v in ((ZERO,ONE) if i<4 else (ZERO,Q(7,20),ONE))
    return y


def check_realizability(denominator: int = 8):
    vals = [Q(k,denominator) for k in range(denominator+1)]
    counts = {}
    for pattern in PATTERNS:
        count=0
        for x,t,g in product(vals,repeat=3):
            y = realize(pattern,x,t,g)
            assert full_objective_from_y(y)==objectives(x,t,g), (pattern,x,t,g,y)
            count+=1
        counts[pattern]=count
    return counts


def main():
    total,efficient,dominated=check_dominators()
    print('Reduced rational grid:',total,'points')
    print('  Points satisfying the characterization:',efficient)
    print('  Other points with exact feasible dominating witnesses:',dominated)
    print('Positive lower-bound identities (sufficiency):',check_sufficiency_identity())
    p=(ONE,Q(9,10),Q(1,2)); q=dominator(*p)
    print('Necessary-condition counterexample:',p,'->',objectives(*p))
    print('  Exact dominator:',q,'->',objectives(*q))
    for pattern,n in check_realizability().items():
        print('Original-coordinate realizability,',pattern+':',n,'/',n,'exact')
    for i in range(1,13):
        p=(TWO_THIRDS,ONE,Q(i,12));q=dominator(*p)
        assert strictly_dominates(objectives(*q),objectives(*p))
        assert objectives(*q)[1:]==objectives(*p)[1:]
    print('Boundary x=2/3, g>0:',12,'exact dominance checks')
    print('PASS: exact rational regression checks. Not a wrapper/CSV certificate.')

if __name__=='__main__':
    main()
