"""Independent check of the WFG2 reference fronts (does not import the generator or wfg_ampl.py; formulas written
again from WFG2.mod). At g = 0 (distances at z*): x1 = (y1 + y2)/2, x2 = (y3 + y4)/2 and
  f1 = 2 (1 - cos(pi x1/2)) (1 - cos(pi x2/2)), f2 = 4 (1 - cos(pi x1/2)) (1 - sin(pi x2/2)), f3 = 6 (1 - x1 cos^2(5 pi x1)).
(1) Finite positions (D, K, DK; y = k/(m-1)): x1 = (k1 + k2)/(2(m-1)) and x2 = (k3 + k4)/(2(m-1)) are exact rationals, so every
    candidate vector is one of (2m-1)^2 vectors indexed by integer sums. Brute-force 3-objective nondominance among all of
    them, in 60-digit arithmetic (cospi/sinpi: exact at half-integers), with no use of the reduction to x1 of the
    proposition; ties (|difference| <= 1e-40) are reported, the closest non-tie difference too. The result must equal
    the stored front.
(2) Continuous x1 (C, CD, CK, CDK; admissible x1 set [0, 1]): x1 of each stored point is recovered from (f1, f2), and
    (a) no point u < x1 - 1e-6 of an independent grid of 2 000 001 admissible values may have h3(u) <= h3(x1) (such a u
    would dominate it: necessary condition); (b) x1 must lie in the Pareto pieces found independently on that grid.
All 7 instances are required; any failure exits with code 1. Usage: python3 wfg2_indep.py <module dir>"""
import sys, os, csv, itertools
import numpy as np
import mpmath as mp

mp.mp.dps = 60
root = sys.argv[1]


def F(x1, x2):
    c = 1 - mp.cospi(x1 / 2)
    return (2 * c * (1 - mp.cospi(x2 / 2)), 4 * c * (1 - mp.sinpi(x2 / 2)), 6 * (1 - x1 * mp.cospi(5 * x1) ** 2))


cat = {r['instance']: r for r in csv.DictReader(open(os.path.join(root, 'catalogue.csv')))}
EXPECTED = ['wfg2_c_8D', 'wfg2_cd_8D', 'wfg2_cdk_8D', 'wfg2_ck_8D', 'wfg2_d_8D', 'wfg2_dk_8D', 'wfg2_k_8D']
failures = []
for inst in EXPECTED:
    if inst not in cat or not os.path.exists(os.path.join(root, 'reference_fronts', inst + '_front.csv')):
        failures.append(f'{inst}: missing'); print(failures[-1]); continue
    r = cat[inst]
    types, m = r['types'], int(r['m'] or 0)
    front = np.loadtxt(os.path.join(root, 'reference_fronts', inst + '_front.csv'), delimiter=',', ndmin=2)
    if all(t != 'C' for t in types[:4]):
        d = 2 * (m - 1)
        V = {(a, b): F(mp.mpf(a) / d, mp.mpf(b) / d) for a in range(d + 1) for b in range(d + 1)}
        keys = list(V); tol = mp.mpf(10) ** -40
        ties = 0; closest = mp.inf; nd = []
        # merge equal vectors exactly (x1 = 0 collapses x2)
        uniq = {}
        for k in keys:
            kk = (0, 0) if k[0] == 0 else k
            uniq.setdefault(kk, V[k])
        U = list(uniq.items())
        for i, (ki, fi) in enumerate(U):
            dom = False
            for j, (kj, fj) in enumerate(U):
                if i == j:
                    continue
                dif = [fj[t] - fi[t] for t in range(3)]
                for dv in dif:
                    if abs(dv) <= tol:
                        ties += 1
                    else:
                        closest = min(closest, abs(dv))
                if all(dv <= tol for dv in dif) and any(dv < -tol for dv in dif):
                    dom = True; break
            if not dom:
                nd.append(fi)
        A = np.array(sorted(tuple(float(v) for v in f) for f in nd)); B = np.array(sorted(map(tuple, front)))
        same = A.shape == B.shape and np.abs(A - B).max() <= 1e-15
        print(f'{inst}: {len(uniq)} distinct candidate vectors, brute-force front {len(nd)}, stored {len(front)}, identical: {same}, '
              f'tied component differences {ties}, closest non-tie difference {mp.nstr(closest, 3)}')
        if not same: failures.append(f'{inst}: stored front differs')
    else:
        # recover x1 of each stored point from f3 = 6 h3(x1) is ambiguous; use f1, f2 and f3 together: c from f1, f2
        # (c = 1 - cos(pi x1/2) is invertible) -> x1, then check the necessary condition on an independent grid
        G = np.linspace(0, 1, 2_000_001); hG = 1 - G * np.cos(5 * np.pi * G) ** 2
        runmin = np.minimum.accumulate(hG)
        # independent Pareto pieces on the grid: h3 below every earlier grid value
        prevmin = np.concatenate([[np.inf], runmin[:-1]]); par = hG < prevmin
        idx = np.flatnonzero(np.diff(par.astype(int))); bounds = np.concatenate([[0.0], G[idx + 1], [1.0]]).reshape(-1, 2)
        delta = 1e-6
        viol = 0; worst = np.inf; outside = 0; per = np.zeros(len(bounds), int)
        for f1, f2, f3 in front:
            a, b = f1 / 2, f2 / 4
            if a == 0 and b == 0:
                per[0] += 1; continue                      # x1 = 0
            # (a, b) = c (1 - cos t, 1 - sin t) on |u - (1, 1)| = 1: c^2 - 2c(a + b) + a^2 + b^2 = 0, larger root
            s = a + b; c = s + np.sqrt(max(2 * a * b, 0.0))
            x1 = 2 / np.pi * np.arccos(1 - c)
            k = np.searchsorted(G, x1 - delta, side='left') - 1  # grid points below x1 - delta
            if k >= 0:
                gap = runmin[k] - f3 / 6; worst = min(worst, gap)
                if gap <= -1e-12:
                    viol += 1
            j = np.flatnonzero((bounds[:, 0] - 1e-6 <= x1) & (x1 <= bounds[:, 1] + 1e-6))
            if len(j): per[j[0]] += 1
            else: outside += 1
        print(f'{inst}: {len(front)} stored points; dominated by an independent grid point u < x1 - 1e-6: {viol} '
              f'(min margin {worst:.3e}); outside the grid Pareto pieces: {outside}; points per piece {per.tolist()}; '
              f'pieces ' + ', '.join(f'[{a:.5f}, {b:.5f}]' for a, b in bounds))
        if viol or outside: failures.append(f'{inst}: {viol} dominated, {outside} outside the pieces')
if failures:
    print('FAIL:', len(failures), 'problem(s)'); [print('  ' + f) for f in failures]; sys.exit(1)
print('PASS: all 7 WFG2 instances')
