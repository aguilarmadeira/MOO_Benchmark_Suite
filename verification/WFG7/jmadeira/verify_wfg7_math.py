"""Independent algebra/regression tests. Exit 1 on any failing assertion.
Does not execute MATLAB/Octave and does not certify a finite Pareto front.
Uses the standard library only. Run: python verify_wfg7_math.py
"""
from math import floor, isfinite
from fractions import Fraction as Q
import itertools
import sys

from wfg7_math import (
    exponent,
    realise,
    reduced,
    objectives,
    sphere,
    PATTERNS,
)


def literal_exponent(u):
    A = .98/49.98
    return .02 + 49.98*(
        A-(1-2*u)*abs(floor(.5-u)+A)
    )


def halton(k, b):
    f, r = 1., 0.
    while k:
        k, a = divmod(k, b)
        f /= b
        r += a*f
    return r


def main():
    maxexp = max(
        abs(exponent(j/10000)-literal_exponent(j/10000))
        for j in range(10001)
    )
    assert maxexp < 3e-14

    print(
        'Exponent: 10001 values; '
        'max |piecewise-literal| = %.3g' % maxexp
    )

    targets = [j/171 for j in range(172)]

    for name, types in PATTERNS.items():
        err = 0.
        fe = 0.
        count = 0

        for a, b in itertools.product(targets, repeat=2):
            y = realise(a, b, types)
            aa, bb, g = reduced(y)

            assert g == 0
            assert all(0 <= v <= 1 for v in y)
            assert all(
                y[i] in (0., 1.)
                for i in range(4)
                if types[i] != 'C'
            )

            err = max(err, abs(aa-a), abs(bb-b))
            fe = max(
                fe,
                max(
                    abs(q-r)
                    for q, r in zip(objectives(y), sphere(a, b))
                ),
            )
            count += 1

        assert err < 1e-12 and fe < 1e-12

        print(
            '%s: %d exact-domain realisations; '
            'max reduced error %.3g; max F error %.3g'
            % (name, count, err, fe)
        )

        witness_err = 0.
        ming = 1.

        for k in range(1, 2001):
            y = [
                halton(7000+k, b)
                for b in (2, 3, 5, 7, 11, 13, 17, 19)
            ]
            for i in range(4):
                if types[i] != 'C':
                    y[i] = round(12*y[i])/12

            a, b, g = reduced(y)
            q = realise(a, b, types)
            fp, fq = objectives(y), objectives(q)

            assert all(v > w for v, w in zip(fp, fq))

            witness_err = max(
                witness_err,
                max(abs(v-w-g) for v, w in zip(fp, fq)),
            )
            ming = min(ming, g)

        print(
            '  2000 off-front points: explicit dominator; '
            'min g %.5g; max delta-F-g %.3g'
            % (ming, witness_err)
        )

    knots = [8, 3, 5, 9]
    N = 12

    def grid(k):
        return [
            Q(7, 20)*Q(j, k)
            if j <= k
            else Q(7, 20)+Q(13, 20)*Q(j-k, N-k)
            for j in range(N+1)
        ]

    V = [grid(k) for k in knots]

    def sl(y):
        if y <= Q(7, 20):
            return (Q(7, 20)-y)/Q(7, 20)
        return (y-Q(7, 20))/Q(13, 20)

    groups = {}

    for ix in itertools.product(range(13), repeat=4):
        d = tuple(V[i][ix[i]] for i in range(4))
        sig = sum(d)
        g = sum(map(sl, d))/4

        if sig not in groups or g < groups[sig][0]:
            groups[sig] = (g, ix)

    assert len(groups) == 16493
    assert groups[Q(7, 5)][0] == 0
    assert min(g for g, ix in groups.values() if g) > 0

    print(
        'Finite intended grid: 28561 distance vectors -> '
        '%d sigma classes (exact rational)' % len(groups)
    )
    print(
        'Finite intended grid: smallest retained positive g =',
        min(g for g, ix in groups.values() if g),
    )

    failures = 0
    invalid = [
        (-.1, .5, 'CCCCCCCC'),
        (.5, 2, 'CDCDCDCD'),
        (.5, .5, 'DDDDDDDD'),
        (float('nan'), 0, 'CCCCCCCC'),
    ]

    for a, b, t in invalid:
        try:
            realise(a, b, t)
        except ValueError:
            failures += 1

    assert failures == 4

    y = [.3, .3, .7, .7] + [.35]*4
    a, b, g = reduced(y)
    assert max(abs(a-.3), abs(b-.7)) > 1e-3

    print(
        'Negative controls: 4 invalid inputs rejected; '
        'naive inverse fails as expected'
    )
    print(
        'PASS. Mathematical tests only; no MATLAB/Octave execution; '
        'finite front NOT enumerated.'
    )


if __name__ == '__main__':
    try:
        main()
    except Exception as e:
        print('FAIL:', repr(e), file=sys.stderr)
        sys.exit(1)
