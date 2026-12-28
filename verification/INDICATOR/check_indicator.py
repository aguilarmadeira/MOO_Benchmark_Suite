#!/usr/bin/env python3
"""Check the indicator references of DTLZ4 and DTLZ4n2 (reference_fronts/indicator/). Those added in 2.1.0 are checked by
verification/COVERAGE/coverage.py.

Usage: python3 check_indicator.py <suite root> [<folder with the files rebuilt by build_indicator.m>]

For every catalogue row of DTLZ4 or DTLZ4n2 with an indicator_reference:
  - the file is a finite array with nobj columns, its vectors distinct and mutually nondominated in double;
  - every vector satisfies |sum f^2 - 1| <= 1e-12 (DTLZ4 and DTLZ4n2: the front lies on the unit sphere);
  - no indicator vector is dominated by a vector of the stored reference by more than 1e-12 in every objective,
    and no stored vector is dominated in that way by an indicator vector;
  - complete references (finite domain): the indicator reference equals the distinct nondominated (in double) part
    of the stored front;
  - sampled references: the file equals the one rebuilt by build_indicator.m, when a rebuild folder is given.
The distance from every stored vector to the indicator reference is reported. Exit code 0 when every check passes.
"""
import csv, os, sys
import numpy as np
from scipy.spatial import cKDTree

TOL = 1e-12


def nondominated(F):
    keep = np.ones(len(F), bool)
    for i in range(len(F)):
        keep[i] = not ((F <= F[i]).all(1) & (F < F[i]).any(1)).any()
    return keep


def dominated_with_margin(A, B, tol):
    """number of rows of A dominated by some row of B by more than tol in every objective"""
    return int(sum(((B <= a - tol).all(1)).any() for a in A))


def main():
    root = sys.argv[1]
    rebuilt = sys.argv[2] if len(sys.argv) > 2 else None
    rows = [r for r in csv.DictReader(open(os.path.join(root, 'catalogue.csv'))) if r.get('indicator_reference') and r['base'].startswith('DTLZ4')]
    if not rows:
        print('no indicator_reference in the catalogue'); return 1
    fails = 0
    for r in rows:
        name, M = r['instance'], int(r['nobj'])
        I = np.loadtxt(os.path.join(root, r['indicator_reference']), delimiter=',', ndmin=2)
        R = np.loadtxt(os.path.join(root, r['reference_front']), delimiter=',', ndmin=2)
        msg = []
        ok = I.shape[1] == M and np.isfinite(I).all()
        ok &= len(np.unique(I, axis=0)) == len(I) and nondominated(I).all()
        sph = np.abs((I ** 2).sum(1) - 1).max(); ok &= sph <= TOL
        d1, d2 = dominated_with_margin(I, R, TOL), dominated_with_margin(R, I, TOL); ok &= d1 == 0 and d2 == 0
        if r['certification_class'] == 'front_certified_complete':
            G = np.unique(R[nondominated(R)], axis=0)
            same = G.shape == I.shape and np.array_equal(G, np.unique(I, axis=0)); ok &= same
            msg.append('equals the nondominated part of the stored front: %s' % same)
        elif rebuilt:
            B = np.loadtxt(os.path.join(rebuilt, name + '_indicator.csv'), delimiter=',', ndmin=2)
            same = B.shape == I.shape and np.array_equal(B, I); ok &= same
            msg.append('equals the rebuilt file: %s' % same)
        cover = cKDTree(I).query(R)[0].max()
        print('%s: %d vectors (stored %d); max |sum f^2 - 1| = %.1e; indicator dominated by stored: %d; '
              'stored dominated by indicator: %d; max distance stored -> indicator %.4f; %s -> %s'
              % (name, len(I), len(R), sph, d1, d2, cover, '; '.join(msg), 'OK' if ok else 'FAIL'))
        fails += not ok
    print('RESULT: %d indicator references, %d failure(s)' % (len(rows), fails))
    return 1 if fails else 0


if __name__ == '__main__':
    sys.exit(main())
