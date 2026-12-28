"""Rigorous interval counterexample to restricting the finite WFG7 front to g=0.
Mathematical rational-grid model with m=13 and distance knot indices0=(5,9,7,9) (release 2.1.0).
Checks ALL 13^4 position combinations at g=0 against one positive-g point.
Uses mpmath.iv; no private generator imports.
Not a complete finite-front certificate.
"""
from fractions import Fraction as Q
from functools import lru_cache
import itertools
import sys

from mpmath import iv

iv.dps = 40


def I(q):
    q = Q(q)
    return iv.mpf(q.numerator)/q.denominator


def e(u):
    if u <= Q(1, 2):
        return Q(1, 50)+Q(49, 25)*u
    return 98*u-48


@lru_cache(None)
def powq(y, ex):
    if y == 0:
        return I(0)
    if y == 1:
        return I(1)
    return I(y)**I(ex)


def objective(p, sigma, g):
    v = [
        powq(
            p[i],
            e((sum(p[i+1:])+sigma)/(7-i)),
        )
        for i in range(4)
    ]

    a = (v[0]+v[1])/2
    b = (v[2]+v[3])/2

    sa = iv.sin(iv.pi*a/2)
    ca = iv.cos(iv.pi*a/2)
    sb = iv.sin(iv.pi*b/2)
    cb = iv.cos(iv.pi*b/2)

    return [
        I(g)+2*sa*sb,
        I(g)+4*sa*cb,
        I(g)+6*ca,
    ]


def main():
    p = (Q(1), Q(11, 12), Q(1), Q(1))
    sigma = Q(27, 20)
    g = Q(1, 28)

    P = objective(p, sigma, g)
    margin = Q(419, 5000)  # 0.0838

    print('Witness positions y1..4:', p)
    print(
        'Witness distances y5..8:',
        (Q(7, 20), Q(7, 20), Q(3, 10), Q(7, 20)),
    )
    print('sigma=', sigma, 'g=', g)

    for j, v in enumerate(P):
        print('F[%d]=' % (j+1), v)

    count = 0
    wins = [0, 0, 0]

    for p0 in itertools.product(
        (Q(j, 12) for j in range(13)),
        repeat=4,
    ):
        A = objective(p0, Q(7, 5), Q(0))
        ok = False

        for j in range(3):
            d = A[j]-P[j]-I(margin)

            if d.a > 0:
                ok = True
                wins[j] += 1
                break

        if not ok:
            raise AssertionError(
                'unresolved or false strict margin: '+str(p0)
            )

        count += 1

    assert count == 28561

    print(
        'All %d zero-distance candidates: '
        'some objective exceeds the witness by > %s'
        % (count, margin)
    )
    print('First certifying component counts:', wins)
    print('PASS (outward-rounded interval comparisons).')
    print(
        'Consequence: no g=0 point dominates P; '
        'at least one efficient point has g>0 in this finite domain.'
    )
    print(
        'This does NOT prove that P itself is efficient, '
        'nor enumerate the finite front.'
    )


if __name__ == '__main__':
    try:
        main()
    except Exception as exc:
        print('FAIL:', repr(exc), file=sys.stderr)
        sys.exit(1)
