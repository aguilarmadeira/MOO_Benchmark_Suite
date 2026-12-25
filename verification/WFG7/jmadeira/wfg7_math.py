"""Independent WFG7 mathematics: 3 objectives, 4 position and 4 distance variables.
No benchmark generator is imported. Inputs are semantic normalised coordinates;
finite labels must first be decoded by the PUBLIC problem interface.
"""
from __future__ import annotations
from math import sin, cos, pi, isfinite
from typing import Sequence

PATTERNS = {
    'C': 'CCCCCCCC',
    'CD': 'CDCDCDCD',
    'CK': 'CKCKCKCK',
    'CDK': 'CKDCDKCK',
}


def exponent(u: float) -> float:
    """Algebraically identical to b_param exponent
    (A=.98/49.98, B=.02, C=50).
    """
    if not isfinite(u) or not 0 <= u <= 1:
        raise ValueError('suffix mean must be finite and in [0,1]')
    return .02 + 1.96*u if u <= .5 else 98*u - 48


def reduced(y: Sequence[float]) -> tuple[float, float, float]:
    if len(y) != 8 or not all(
        isfinite(v) and 0 <= v <= 1 for v in y
    ):
        raise ValueError('expected 8 finite coordinates in [0,1]')

    v = [
        y[i]**exponent(sum(y[i+1:])/(7-i))
        for i in range(4)
    ]

    g = sum(
        (.35-a)/.35 if a <= .35 else (a-.35)/.65
        for a in y[4:]
    )/4

    return (v[0]+v[1])/2, (v[2]+v[3])/2, g


def sphere(a: float, b: float) -> tuple[float, float, float]:
    if not (
        isfinite(a) and isfinite(b)
        and 0 <= a <= 1 and 0 <= b <= 1
    ):
        raise ValueError('sphere parameters must be in [0,1]')

    sa = 0. if a == 0 else 1. if a == 1 else sin(pi*a/2)
    ca = 1. if a == 0 else 0. if a == 1 else cos(pi*a/2)
    sb = 0. if b == 0 else 1. if b == 1 else sin(pi*b/2)
    cb = 1. if b == 0 else 0. if b == 1 else cos(pi*b/2)

    return 2*sa*sb, 4*sa*cb, 6*ca


def objectives(y: Sequence[float]) -> tuple[float, float, float]:
    a, b, g = reduced(y)
    return tuple(g+v for v in sphere(a, b))


def realise(
    a: float,
    b: float,
    types: Sequence[str],
) -> list[float]:
    if len(types) != 8 or any(t not in 'CDK' for t in types):
        raise ValueError('expected eight C/D/K type symbols')

    if not (
        isfinite(a) and isfinite(b)
        and 0 <= a <= 1 and 0 <= b <= 1
    ):
        raise ValueError('target positions must lie in [0,1]')

    v = [0.]*4

    for start, target in ((0, a), (2, b)):
        i, j = start, start+1

        if types[i] == 'C' and types[j] == 'C':
            v[i] = v[j] = target

        elif types[i] == 'C' or types[j] == 'C':
            c = i if types[i] == 'C' else j
            f = j if c == i else i
            v[f] = 0. if target <= .5 else 1.
            v[c] = 2*target-v[f]

        else:
            raise ValueError(
                'each position pair must contain a continuous coordinate'
            )

    y = [0.]*4 + [.35]*4

    for i in range(3, -1, -1):
        e = exponent(sum(y[i+1:])/(7-i))
        y[i] = v[i] if v[i] in (0., 1.) else v[i]**(1/e)

    return y
