"""Independent check of the WFG4 / WFG5 / WFG6 reference fronts (does not import the generator or wfg_ampl.py; the
transformations are written again from the AMPL models). Usage: python3 wfg46_indep.py <module dir> <family> [candidate dir]

Finite instances (D, K, DK): wfg46_finite_enum.m (Octave, public wrapper only) has verified the reduction (every distance
vector other than d* is strictly dominated by d* with the same positions, f = g(d) + S h(x(p))) and written the images of
ALL m^4 position vectors at d*. Here: brute-force 3-objective nondominance among all distinct candidates must equal the
stored front (efficiency and completeness); by the proposition every distinct candidate is efficient.
Continuous / mixed: every stored vector must lie on the scaled sphere (f1/2)^2 + (f2/4)^2 + (f3/6)^2 = 1 (g = 0), and its
(x1, x2), recovered from f, must lie in the admissible images X1, X2 of the position pairs (computed here from the node
values); as a regression, no stored point may be dominated by any of 20 000 Halton decision vectors of the instance.
All seven instances are required; any failure exits with code 1."""
import sys, os, csv, glob, math
import numpy as np

root, fam = sys.argv[1], sys.argv[2].upper(); cdir = sys.argv[3] if len(sys.argv) > 3 else os.path.dirname(os.path.abspath(__file__))
TOL = 1e-12; S = np.array([2.0, 4.0, 6.0])   # equal-vector / dominance tolerance (double precision)


def s_multi(y):        # WFG4.mod t1 (A = 30, B = 10, C = 0.35)
    q = np.abs(y - 0.35) / (2 * (np.floor(0.35 - y) + 0.35))
    return (1 + np.cos(122 * np.pi * (0.5 - q)) + 40 * q ** 2) / 12


def s_decept(y):       # WFG5.mod t1 (A = 0.35, B = 0.001, C = 0.05)
    A, B, C = 0.35, 0.001, 0.05
    return 1 + (np.abs(y - A) - B) * ((np.floor(y - A + B) * (1 - C + (A - B) / B)) / (A - B)
                                      + (np.floor(A + B - y) * (1 - C + (1 - A - B) / B)) / (1 - A - B) + 1 / B)


def s_lin(y):
    return np.abs(y - 0.35) / np.abs(np.floor(0.35 - y) + 0.35)


def pos_t(y):
    return s_multi(y) if fam == 'WFG4' else (s_decept(y) if fam == 'WFG5' else y)


def pair(a, b):
    return (a + b + 2 * np.abs(a - b)) / 3 if fam == 'WFG6' else (a + b) / 2


def dist_g(Y):         # Y: (n, 4) distance y values
    if fam == 'WFG4':
        t = s_multi(Y); return t.mean(1)
    if fam == 'WFG5':
        t = s_decept(Y); return t.mean(1)
    t = s_lin(Y); L = 4; num = np.zeros(len(Y))
    for j in range(L):
        num += t[:, j]
        for k in range(L - 1):
            num += np.abs(t[:, j] - t[:, (j + k + 1) % L])
    return num / 10


def F_of(x1, x2, g):
    a, b = np.pi * x1 / 2, np.pi * x2 / 2
    h = np.stack([np.sin(a) * np.sin(b), np.sin(a) * np.cos(b), np.cos(a)], -1)
    return g[:, None] + S * h


def distinct(F):
    """one representative per cluster of vectors within TOL (Chebyshev; union-find over k-d tree pairs). Equal vectors
    evaluated by different routes in double precision differ by up to ~1e-14 (conditioning of s_multi / s_decept), and a
    lexicographic sort does not keep them adjacent."""
    from scipy.spatial import cKDTree
    par = np.arange(len(F))
    def find(i):
        while par[i] != i:
            par[i] = par[par[i]]; i = par[i]
        return i
    for a, b in cKDTree(F).query_pairs(TOL, p=np.inf, output_type='ndarray'):
        ra, rb = find(a), find(b)
        if ra != rb: par[max(ra, rb)] = min(ra, rb)
    roots = np.array([find(i) for i in range(len(F))])
    return F[np.unique(roots)]


def nondominated(F, chunk=500):
    nd = np.ones(len(F), bool)
    for s in range(0, len(F), chunk):
        A = F[s:s + chunk]; le = np.ones((len(A), len(F)), bool); lt = np.zeros((len(A), len(F)), bool)
        for j in range(3):
            d = F[None, :, j] - A[:, None, j]; le &= d <= TOL; lt |= d < -TOL
        nd[s:s + chunk] = ~(le & lt).any(1)
    return F[nd]


def image(ta, tb, m):
    """X of a pair as a list of [lo, hi] (closed intervals or points)"""
    nodes = pos_t(np.arange(m) / (m - 1)) if m > 1 else None
    if ta == 'C' and tb == 'C':
        return [[0.0, 1.0]]
    if ta != 'C' and tb != 'C':
        v = sorted({round(float(pair(a, b)), 15) for a in nodes for b in nodes}); return [[x, x] for x in v]
    iv = []
    for v in nodes:
        lo, hi = (2 * v / 3, max(v, 1 - v / 3)) if fam == 'WFG6' else (v / 2, (1 + v) / 2)
        iv.append([lo, hi])
    iv.sort(); out = [iv[0]]
    for a, b in iv[1:]:
        if a <= out[-1][1] + 1e-15: out[-1][1] = max(out[-1][1], b)
        else: out.append([a, b])
    return out


def halton(i, b):
    f, r = 1.0, 0.0
    while i > 0:
        f /= b; r += f * (i % b); i //= b
    return r


cat = {r['instance']: r for r in csv.DictReader(open(os.path.join(root, 'catalogue.csv')))}
expected = [f'{fam.lower()}_{p}_8D' for p in ['c', 'cd', 'cdk', 'ck', 'd', 'dk', 'k']]
failures = []
for inst in expected:
    path = os.path.join(root, 'reference_fronts', inst + '_front.csv')
    if inst not in cat or not os.path.exists(path):
        failures.append(f'{inst}: missing'); print(failures[-1]); continue
    types, m = cat[inst]['types'], int(cat[inst]['m'] or 0)
    Sf = np.loadtxt(path, delimiter=',', ndmin=2)
    if Sf.shape[1] != 3 or not np.isfinite(Sf).all():
        failures.append(f'{inst}: not a finite n x 3 array'); print(failures[-1]); continue
    pat = inst.split('_')[1]
    if pat in ('d', 'k', 'dk'):
        cf = os.path.join(cdir, f'cand_{inst}.csv')
        if not os.path.exists(cf):
            failures.append(f'{inst}: candidate file missing'); print(failures[-1]); continue
        Cd = distinct(np.loadtxt(cf, delimiter=','))
        N = nondominated(Cd); B = distinct(Sf)
        from scipy.spatial import cKDTree
        d1 = cKDTree(B).query(N, p=np.inf)[0].max(); d2 = cKDTree(N).query(B, p=np.inf)[0].max()
        same = len(N) == len(B) and max(d1, d2) <= 1e-12
        print(f'{inst}: {len(Cd)} distinct candidate vectors (all m^4 positions at d*), brute-force front {len(N)}, stored {len(Sf)}, identical: {same}')
        if not same:
            failures.append(f'{inst}: stored front differs from the brute-force front')
    else:
        r = np.sqrt(((Sf / S) ** 2).sum(1))
        x1 = 2 / np.pi * np.arccos(np.clip(Sf[:, 2] / 6, -1, 1))
        x2 = np.where(x1 > 1e-9, 2 / np.pi * np.arctan2(Sf[:, 0] / 2, Sf[:, 1] / 4), 0.0)
        X1 = image(types[0], types[1], m); X2 = image(types[2], types[3], m)
        inX = lambda x, X: np.any([(x >= a - 1e-9) & (x <= b + 1e-9) for a, b in X], axis=0)
        ok = (np.abs(r - 1) <= 1e-12) & inX(x1, X1) & (inX(x2, X2) | (x1 <= 1e-9))
        # regression: Halton decision vectors of the instance (continuous coordinates uniform, finite ones on the nodes)
        H = np.array([[halton(i, p) for p in (2, 3, 5, 7, 11, 13, 17, 19)] for i in range(1, 20001)])
        Y = np.where(np.array([t == 'C' for t in types]), H, np.floor(H * m) / max(m - 1, 1) if m > 1 else H)
        Y = np.clip(Y, 0, 1)
        T = pos_t(Y[:, :4]); FH = F_of(pair(T[:, 0], T[:, 1]), pair(T[:, 2], T[:, 3]), dist_g(Y[:, 4:]))
        dom = 0
        for s in range(0, len(Sf), 500):
            A = Sf[s:s + 500]; D = FH[None, :, :] - A[:, None, :]
            dom += int(((D <= 0).all(2) & (D < 0).any(2)).any(1).sum())
        print(f'{inst}: {len(Sf)} stored points; on the scaled sphere (|r - 1| <= 1e-12) and (x1, x2) in X1 x X2: {int(ok.sum())} '
              f'(max |r - 1| {np.abs(r - 1).max():.1e}); X1 = {[[round(a, 4), round(b, 4)] for a, b in X1][:4]}; '
              f'dominated by a Halton decision vector: {dom}')
        if ok.sum() != len(Sf): failures.append(f'{inst}: {len(Sf) - int(ok.sum())} points off the characterisation')
        if dom: failures.append(f'{inst}: {dom} points dominated by Halton decision vectors')
if failures:
    print('FAIL:', len(failures), 'problem(s)'); [print('  ' + f) for f in failures]; sys.exit(1)
print(f'PASS: all 7 {fam} instances')
