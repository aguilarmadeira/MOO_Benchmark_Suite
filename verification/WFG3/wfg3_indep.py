"""Independent check of the WFG3 reference fronts (does not import the generator).
Usage: python3 wfg3_indep.py <module dir> [candidate dir]

Finite instances (D, K, DK): the candidate CSV written by wfg3_finite_enum.m (Octave, public wrapper only) holds the image
of EVERY admissible decision vector: f depends on z only through x1(z1,z2), t(z3,z4), g(z5..z8), and every combination of
the three admissible value sets was evaluated by the wrapper. The 3-objective nondominated set of all distinct
candidates (double precision, tolerance 1e-12; the smallest gap between distinct objective values is reported and must be
far above it) must equal
the stored front: this checks efficiency AND completeness.

Continuous / mixed instances (C, CD, CK, CDK): (x1, g) of each stored point are recovered from f
(22 x1 = 2 f1 + f2 - 3 f3 + 18, g = f3 - 6 + 6 x1) and t from f1; each point must satisfy the characterisation
(g = 0, or t = 1, x1 > 2/3, g > 0) with (x1, t, g) in [0,1]^3. As a regression (not a proof), no stored point may be
dominated by any of 20 000 Halton points of the reduced cube.
Every component of each stored vector is checked against the vector of the part it is claimed to lie on
(F0: (x1, 2 x1, 6 - 6 x1); F+: f(x1, 1, g)), with absolute tolerance EPS = 1e-12.
All seven instances are required. Any failure (missing file, front mismatch, point outside the characterisation,
dominated point) is listed and the script exits with code 1; PASS exits with 0."""
import sys, os, glob
import numpy as np

root = sys.argv[1]; cdir = sys.argv[2] if len(sys.argv) > 2 else os.path.dirname(os.path.abspath(__file__))
TOL = 1e-12


def distinct(F):
    o = np.lexsort((F[:, 2], F[:, 1], F[:, 0])); F = F[o]
    keep = np.ones(len(F), bool)
    keep[1:] = np.any(np.abs(np.diff(F, axis=0)) > TOL, axis=1)
    return F[keep]


def nondominated(F, chunk=500):
    """returns the nondominated set and, per objective, the smallest gap between distinct values (> TOL): if it is far
    above TOL, every comparison at tolerance TOL is decided as it would be exactly, and dominance is transitive.
    The vectors are taken by increasing sum of the objectives, so a vector can only be dominated by an earlier one, and
    it is enough to compare it with the nondominated vectors found so far and with its own block (2.1.0; up to 2.0.2 all
    pairs were compared, with the same result)"""
    def dominated(A, Q):
        le = np.ones((len(A), len(Q)), bool); lt = np.zeros((len(A), len(Q)), bool)
        for j in range(3):
            d = Q[None, :, j] - A[:, None, j]                 # vector q minus point p
            le &= d <= TOL; lt |= d < -TOL
        return (le & lt).any(1)
    o = np.argsort(F.sum(1), kind='stable'); nd = np.zeros(len(F), bool)
    for s in range(0, len(F), chunk):
        i = o[s:s + chunk]; i = i[~dominated(F[i], F[nd])]
        nd[i[~dominated(F[i], F[i])]] = True
    gaps = []
    for j in range(3):
        u = np.unique(F[:, j]); dd = np.diff(u); dd = dd[dd > TOL]
        gaps.append(dd.min() if dd.size else np.inf)
    return F[nd], min(gaps)


def halton(i, b):
    f, r = 1.0, 0.0
    while i > 0:
        f /= b; r += f * (i % b); i //= b
    return r


def fred(x, t, g):
    s = 2 * t - 1
    return np.stack([x + g * (1 + x * s), 2 * x + g * (1 - 2 * x * s), 6 - 6 * x + g], -1)


EPS = 1e-12           # absolute tolerance on objective vectors (|f| <= 9)
EXPECTED = ['wfg3_c_8D', 'wfg3_cd_8D', 'wfg3_cdk_8D', 'wfg3_ck_8D', 'wfg3_d_8D', 'wfg3_dk_8D', 'wfg3_k_8D']
failures = []
paths = {os.path.basename(p)[:-len('_front.csv')]: p for p in glob.glob(os.path.join(root, 'reference_fronts', 'wfg3_*_front.csv'))}
for inst in EXPECTED:
    if inst not in paths:
        failures.append(f'{inst}: reference front missing'); print(failures[-1]); continue
    pat = inst.split('_')[1]
    S = np.loadtxt(paths[inst], delimiter=',', ndmin=2)
    if S.shape[1] != 3 or not np.isfinite(S).all():
        failures.append(f'{inst}: front file not a finite n x 3 array'); print(failures[-1]); continue
    if pat in ('d', 'k', 'dk'):
        cf = os.path.join(cdir, f'cand_{pat}.csv')
        if not os.path.exists(cf):
            failures.append(f'{inst}: candidate file missing ({cf})'); print(failures[-1]); continue
        C = distinct(np.loadtxt(cf, delimiter=','))
        N, closest = nondominated(C)
        B = distinct(S)
        from scipy.spatial import cKDTree          # set equality up to 1e-12 (row order can differ at rounding level)
        d1 = cKDTree(B).query(N, p=np.inf)[0].max(); d2 = cKDTree(N).query(B, p=np.inf)[0].max()
        same = len(N) == len(B) and max(d1, d2) <= 1e-12
        print(f'{inst}: {len(C)} distinct candidate vectors, enumerated front {len(N)}, stored {len(S)}, identical: {same}, '
              f'smallest gap between distinct objective values {closest:.2e} (tolerance {TOL:g})')
        if not same:
            failures.append(f'{inst}: stored front differs from the enumerated front')
        if not closest > 1e3 * TOL:
            failures.append(f'{inst}: distinct objective values closer than 1e3 x tolerance')
    else:
        f1, f2, f3 = S.T
        x = (2 * f1 + f2 - 3 * f3 + 18) / 22; g = f3 - 6 + 6 * x
        inbox = (x > -EPS) & (x < 1 + EPS) & (g > -EPS) & (g < 1 + EPS)
        on0 = np.abs(g) <= EPS
        # every component is checked against the vector of the claimed part, not only the recovered parameters
        r0 = np.abs(S - np.stack([x, 2 * x, 6 - 6 * x], -1)).max(1)
        rp = np.abs(S - fred(x, np.ones_like(x), g)).max(1)
        ok = inbox & ((on0 & (r0 <= EPS)) | (~on0 & (g > EPS) & (x > 2 / 3 + EPS) & (rp <= EPS)))
        H = np.array([[halton(i, 2), halton(i, 3), halton(i, 5)] for i in range(1, 20001)])
        FH = fred(H[:, 0], H[:, 1], H[:, 2])
        dom = 0
        for st in range(0, len(S), 200):
            A = S[st:st + 200]
            D = FH[None, :, :] - A[:, None, :]
            dom += int(((D <= 0).all(2) & (D < 0).any(2)).any(1).sum())
        xmin = x[~on0].min() if (~on0).any() else float('nan')
        print(f'{inst}: {len(S)} stored points; satisfy the characterisation (all three components within {EPS:g}): {int(ok.sum())}; '
              f'on F0 {int(on0.sum())} (max residual {r0[on0].max() if on0.any() else 0:.1e}), on F+ {int((~on0).sum())} '
              f'(min x1 there {xmin:.6f}, max residual {rp[~on0].max() if (~on0).any() else 0:.1e}); dominated by a Halton point of [0,1]^3: {dom}')
        if ok.sum() != len(S):
            failures.append(f'{inst}: {len(S) - int(ok.sum())} points outside the characterisation')
        if dom:
            failures.append(f'{inst}: {dom} points dominated by Halton points')
if failures:
    print('FAIL:', len(failures), 'problem(s)'); [print('  ' + f) for f in failures]
    sys.exit(1)
print('PASS: all', len(EXPECTED), 'WFG3 instances')
