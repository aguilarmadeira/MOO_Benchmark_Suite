#!/usr/bin/env python3
"""Coverage of the reference fronts: how well the stored samples represent the true fronts (release 2.1.0).

  python3 coverage.py audit  <suite root> <out.csv>        every sampled reference against its true front
  python3 coverage.py hv     <suite root> <out.csv>        ideal, nadir and hypervolume of the true front, main collection
  python3 coverage.py select <suite root> <instance> <out> positions of an evenly spread indicator reference (see realise.m)
  python3 coverage.py compare <suite root> <out.csv>       stored sample against evenly spread reference, in five measures
  python3 coverage.py check  <suite root>                  checks the evenly spread indicator references and coverage.csv

Only the public files are read. Requires Python 3 with numpy, scipy and moocore (exact hypervolume).

Everything is measured with the objectives scaled by the ideal and the nadir of the true front (columns front_ideal and
front_nadir), and the hypervolume has the reference point 1.1 in every objective.
  deficit   1 - (hypervolume of the reference) / (hypervolume of the true front)
  hole      largest distance found from a point of the true front to the nearest reference vector: dense points of the front, then
            a local search from the worst ones (a lower bound of the largest distance)
  effective size   1 / sum(w^2), w = share of the front (thinned to an even spread) that is nearest to each vector
Limits: a deficit above 1 % or a largest hole above 0.05.

compare measures the hypervolume deficit, IGD, IGD+, the 95th percentile of the distances and the largest distance found, for
the samples with four or five objectives and for WFG1 CD and CK. The two references have the same number of vectors. There are
two independent validation sets of 200000 points of the front (20000 for IGD+): the first weighted by the area of the front, the
second uniform in the position variables. comparison.csv has the result. An evenly spread reference is adopted only if it is
better than the stored sample in every measure and in both sets.

The true fronts are those of docs/FRONTS_AND_WFG_AUDIT.md, written here as a function of the position variables, each of which
covers a union of intervals ('C') or a finite set of levels ('L')."""
import csv, itertools, math, os, re, sys, time
from functools import partial
from multiprocessing import Pool
import numpy as np
import moocore
from scipy.spatial import cKDTree
from scipy.optimize import brentq
from scipy.stats import qmc

LIMIT_DEFICIT, LIMIT_HOLE = 0.01, 0.05
ROOT = '.'


# ---------------------------------------------------------------- catalogue and wrappers
def catalogue():
    return list(csv.DictReader(open(os.path.join(ROOT, 'catalogue.csv'))))


def load(path):
    return np.loadtxt(os.path.join(ROOT, path), delimiter=',', ndmin=2)


def levels(r, j):
    """values that the discrete or categorical variable j takes in the original problem (T is read from the wrapper)"""
    s = open(os.path.join(ROOT, r['wrapper'])).read(); n, m = int(r['n']), int(r['m'])
    vec = lambda t: np.array([float(x.replace('NaN', 'nan')) for x in t.replace(',', ' ').split()])
    get = lambda k: re.search(r'\n' + k + r' = \[([^\]]*)\]', s)[1]
    tk, tv = (np.array([vec(q) for q in get(k).split(';')]) for k in ('tk', 'tv'))
    if tk.shape[0] != n: tk, tv = tk.T, tv.T
    k = ~np.isnan(tk[j]); lb, ub = vec(get('lb'))[j], vec(get('ub'))[j]
    return np.interp(np.arange(m) / (m - 1), np.r_[0, tk[j][k], 1], np.r_[lb, tv[j][k], ub])


# ---------------------------------------------------------------- true fronts
def simplex(u):
    p = np.full_like(u[0], .5); F = []
    for x in u: F.append(p * (1 - x)); p = p * x
    return np.stack([p] + F[::-1], -1)


def sphere(u):
    p = np.ones_like(u[0]); F = []
    for x in u: F.append(p * np.sin(np.pi / 2 * x)); p = p * np.cos(np.pi / 2 * x)
    return np.stack([p] + F[::-1], -1)


def wfg_concave(u):
    a, b = np.pi / 2 * u[0], np.pi / 2 * u[1]
    return np.stack([2 * np.sin(a) * np.sin(b), 4 * np.sin(a) * np.cos(b), 6 * np.cos(a)], -1)


def wfg_convex(h3):
    def f(u):
        a, b = 1 - np.cos(np.pi / 2 * u[0]), np.pi / 2 * u[1]
        return np.stack([2 * a * (1 - np.cos(b)), 4 * a * (1 - np.sin(b)), 6 * h3(u[0])], -1)
    return f


def phi(t): return t * (1 + np.sin(3 * np.pi * t))
def h_zdt3(x): return 1 - np.sqrt(x) - x * np.sin(10 * np.pi * x)
def h_wfg1(x): return 1 - x - np.cos(10 * np.pi * x + np.pi / 2) / (10 * np.pi)
def h_wfg2(x): return 1 - x * np.cos(5 * np.pi * x) ** 2


def pieces(h, n=2000001):
    """intervals of [0, 1] where h is below its values at every smaller argument"""
    x = np.linspace(0, 1, n); y = h(x); k = np.r_[True, y[1:] < np.minimum.accumulate(y)[:-1]]; d = np.diff(np.r_[0, k.astype(int), 0])
    return [(x[i], x[j - 1]) for i, j in zip(np.flatnonzero(d == 1), np.flatnonzero(d == -1))]


def wfg1_mean(m, t, p, q):
    """x = weighted mean of the variables p and q of WFG1 after b_poly(0.02): union of one interval per level"""
    w = {p: 2 * p + 2, q: 2 * q + 2}; c, d = (p, q) if t[p] == 'C' else (q, p); assert t[c] == 'C' and t[d] != 'C'
    s = w[c] + w[d]; iv = [(w[d] * v / s, (w[c] + w[d] * v) / s) for v in (np.arange(m) / (m - 1)) ** .02]; out = [list(iv[0])]
    for a, b in iv[1:]:
        if a <= out[-1][1]: out[-1][1] = b
        else: out.append([a, b])
    return ('C', [tuple(x) for x in out])


def model(r):
    """(f, axes) of the true front of a sampled instance; (None, None) for the families of special()"""
    b, m, t, M = r['base'], int(r['m']), r['types'], int(r['nobj']); U = ('C', [(0., 1.)]); L = ('L', np.arange(m) / (m - 1)) if m else None
    ax = lambda k: [U if c == 'C' else L for c in t[:k]]; curve = lambda g, iv=U: ((lambda u: np.stack([u[0], g(u[0])], -1)), [iv])
    if b.startswith('DTLZ1'): return simplex, ax(M - 1)
    if b.startswith(('DTLZ2', 'DTLZ3')) or b == 'DTLZ5n2': return sphere, ax(M - 1)
    if b.startswith('DTLZ4'): return sphere, [a if a[0] == 'C' else ('L', a[1] ** 100) for a in ax(M - 1)]
    if b == 'DTLZ5': return (lambda u: np.stack([np.cos(np.pi / 2 * u[0]) / 2 ** .5] * 2 + [np.sin(np.pi / 2 * u[0])], -1)), [U]
    if b == 'DTLZ6':
        q = np.arange(max(m, 2)) / (max(m, 2) - 1); y = -phi(q); lv = q[np.r_[True, y[1:] < np.minimum.accumulate(y)[:-1]]]; pc = pieces(lambda x: -phi(x))
        return (lambda u: np.stack([u[0], u[1], 6 - phi(u[0]) - phi(u[1])], -1)), [('C', pc) if c == 'C' else ('L', lv) for c in t[:2]]
    if b == 'DTLZ6n2': return curve(lambda x: 4 - phi(x), ('C', pieces(lambda x: -phi(x))))
    if b in ('ZDT1', 'ZDT4'): return curve(lambda x: 1 - np.sqrt(x))
    if b == 'ZDT2': return curve(lambda x: 1 - x * x)
    if b == 'ZDT3': return curve(h_zdt3, ('C', pieces(h_zdt3)))
    if b == 'ZDT6':
        x = np.linspace(0, 1, 4000001); return curve(lambda x: 1 - x * x, ('C', [((1 - np.exp(-4 * x) * np.sin(6 * np.pi * x) ** 6).min(), 1.)]))
    if b == 'WFG1': return wfg_convex(h_wfg1), [wfg1_mean(m, t, 0, 1), wfg1_mean(m, t, 2, 3)] if m else [U, U]
    if b == 'WFG2': return wfg_convex(h_wfg2), [('C', pieces(h_wfg2)), U]
    if b in ('WFG4', 'WFG5'):
        iv = [(float(p), float(q)) for p, q in re.findall(r'\(([\d.]+), ([\d.]+)\)', r['front_completeness'])]; return wfg_concave, [('C', [iv[0]]), ('C', [iv[1]])]
    if b in ('WFG6', 'WFG7', 'WFG8', 'WFG9'): return wfg_concave, [U, U]
    return None, None


def special(r, N):
    """dense points of the fronts that are not a product of position sets: WFG3, BK1, Fonseca, MOP2, ZLT1"""
    b, m, t = r['base'], int(r['m']), r['types']; mesh = lambda *a: [v.ravel() for v in np.meshgrid(*a)]
    if b == 'WFG3':
        x = np.linspace(0, 1, 4 * N); A = np.stack([x, 2 * x, 6 - 6 * x], -1); x, g = mesh(np.linspace(2 / 3, 1, N), np.linspace(0, 1, N))
        return np.r_[A, np.stack([x + g * (1 + x), 2 * x + g * (1 - 2 * x), 6 - 6 * x + g], -1)]
    if b in ('BK1', 'Fonseca'):
        if b == 'BK1': f, s0, s1 = (lambda x, y: np.stack([x * x + y * y, (x - 5) ** 2 + (y - 5) ** 2], -1)), 0, 5
        else: f, s0, s1 = (lambda x, y: np.stack([1 - np.exp(-(x - 1) ** 2 - (y + 1) ** 2), 1 - np.exp(-(x + 1) ** 2 - (y - 1) ** 2)], -1)), -1, 1
        if not m: s = np.linspace(s0, s1, 50 * N); return f(s, s if b == 'BK1' else -s)
        F = f(*mesh(np.linspace(s0, s1, N), levels(r, 1)))
    elif b == 'MOP2':
        f = lambda X: np.stack([1 - np.exp(-((X - .5) ** 2).sum(-1)), 1 - np.exp(-((X + .5) ** 2).sum(-1))], -1)
        if not m: return f(np.stack([np.linspace(-.5, .5, 50 * N)] * 4, -1))
        a, c = [v[np.abs(v) <= .75] for v in (levels(r, i) for i in range(4) if t[i] != 'C')]; s, d, e = mesh(np.linspace(-.5, .5, N), a, c); F = f(np.stack([s, s, d, e], -1))
    else:
        dist = lambda X: np.stack([(X ** 2).sum(1) - 2 * X[:, i] + 1 for i in range(3)], -1)
        if not m: x, y = mesh(np.linspace(0, 1, N), np.linspace(0, 1, N)); k = x + y <= 1 + 1e-12; return dist(np.stack([x, y, 1 - x - y], -1)[k])
        nc = t[:3].count('C'); lv = lambda i: (lambda v: v[(v > -.2) & (v < 1.2)])(levels(r, i))
        F = dist(np.stack(mesh(*[np.linspace(0, 1, N if nc == 2 else N * N // 40) if t[i] == 'C' else lv(i) for i in range(3)]), -1))
    return F[moocore.is_nondominated(F, keep_weakly=False)]


def dense(r, N):
    f, A = model(r)
    if A is None: return special(r, N)
    ax = []
    for a in A:
        T = sum(q - p for p, q in a[1]) if a[0] == 'C' else 0
        ax.append(a[1] if a[0] == 'L' else np.concatenate([np.linspace(p, q, max(2, int(np.ceil(N * (q - p) / T)) + 1)) for p, q in a[1]]))
    return f([g.ravel() for g in np.meshgrid(*ax, indexing='ij')])


def values(A, S):
    """position values for parameters S in [0, 1]: along the union of intervals, or the level already stored in S"""
    U = []
    for j, a in enumerate(A):
        if a[0] == 'L': U.append(S[:, j]); continue
        iv = np.array(a[1]); w = np.r_[0, np.cumsum(iv[:, 1] - iv[:, 0])]; s = S[:, j] * w[-1]; k = np.clip(np.searchsorted(w, s, side='right') - 1, 0, len(iv) - 1); U.append(np.minimum(iv[k, 0] + s - w[k], iv[k, 1]))
    return U


def random_points(A, n):
    rng = np.random.default_rng(0); S = np.stack([rng.random(n) if a[0] == 'C' else rng.choice(a[1], n) for a in A], -1)
    for j, a in enumerate(A):
        if a[0] == 'C': S[j * n // 40:(j + 1) * n // 40, j] = rng.integers(0, 2, len(S[j * n // 40:(j + 1) * n // 40]))     # also the ends
    return S


# ---------------------------------------------------------------- ideal and nadir of the true front
def peak(g, dg, a, b):
    """largest value of g and its position, from the root of the derivative dg between a and b"""
    t = brentq(dg, a, b, xtol=1e-16, rtol=1e-15); return float(g(t)), t


def zlt1_extremes(r):
    """mixed patterns of ZLT1: the efficient points are those that no admissible point dominates. For fixed finite x1..x3 the best
    continuous values against a point p solve min |q|^2 + 2 max(p - q), which has a closed form. The largest value of each
    objective over the efficient points is found by a local search."""
    J = [i for i in range(3) if r['types'][i] == 'C']; K = [i for i in range(3) if i not in J]; f = lambda X: np.stack([(X ** 2).sum(1) - 2 * X[:, i] + 1 for i in range(3)], -1)
    lev = [levels(r, i) for i in K]; lev = [v[(v > -.2) & (v < 1.2)] for v in lev]; LV = np.stack([v.ravel() for v in np.meshgrid(*lev, indexing='ij')], -1)

    def efficient(P):
        c = P[:, J]; s0 = c.max(1) - 1
        if len(J) == 2: t = (c.sum(1) - 1) / 2; s0 = np.where(c.min(1) >= t, t, s0)
        ok = np.ones(len(P), bool)
        for L in LV:
            t = np.maximum(s0, (P[:, K] - L).max(1)); ok &= (np.maximum(c - t[:, None], 0) ** 2).sum(1) + 2 * t + (L ** 2).sum() - (P ** 2).sum(1) >= -1e-14
        return ok
    rng = np.random.default_rng(1); F = load(r['reference_front']); lo, hi = F.min(0), F.max(0)
    for m in range(3):
        for sign in (1, -1):
            k = rng.integers(len(LV), size=400000); u = rng.random((400000, len(J))); P = np.empty((400000, 3)); P[:, K] = LV[k]; P[:, J] = u; P = P[P[:, J].sum(1) <= 1]; step = .05
            P = P[efficient(P)]; P = P[np.argsort(-sign * f(P)[:, m])[:200]]
            for _ in range(60):
                Q = np.repeat(P, 60, 0); Q[:, J] = np.clip(Q[:, J] + step * rng.standard_normal((len(Q), len(J))), 0, 1); Q = Q[Q[:, J].sum(1) <= 1]; Q = np.r_[P, Q[efficient(Q)]]; P = Q[np.argsort(-sign * f(Q)[:, m])[:200]]; step *= .65
            v = f(P[:1])[0, m]
            if sign == 1: hi[m] = max(hi[m], v)
            else: lo[m] = min(lo[m], v)
    return lo, hi


def dphi(t): return 1 + np.sin(3 * np.pi * t) + 3 * np.pi * t * np.cos(3 * np.pi * t)


def extremes(r):
    """ideal and nadir of the true front. The stored reference attains them, except in ZDT3, ZDT6, DTLZ6, DTLZ6n2 and mixed ZLT1"""
    F = load(r['reference_front']); lo, hi = F.min(0), F.max(0); b = r['base']
    if r['front_file'] != 'sample': return lo, hi
    if b == 'ZDT3': v, x = peak(lambda t: -h_zdt3(t), lambda t: .5 / t ** .5 + np.sin(10 * np.pi * t) + 10 * np.pi * t * np.cos(10 * np.pi * t), .84, .86); return np.array([0, -v]), np.array([x, 1.])
    if b == 'ZDT6': t = math.atan(9 * math.pi) / (6 * math.pi); v = 1 - math.exp(-4 * t) * math.sin(6 * math.pi * t) ** 6; return np.array([v, 0.]), np.array([1., 1 - v * v])
    if b == 'DTLZ6n2': v, x = peak(phi, dphi, .85, .87); return np.array([0, 4 - v]), np.array([x, 4.])
    if b == 'DTLZ6':
        v, x = peak(phi, dphi, .85, .87); best = [(v, x) if t == 'C' else max((phi(q), q) for q in model(r)[1][i][1]) for i, t in enumerate(r['types'][:2])]
        return np.array([0, 0, 6 - best[0][0] - best[1][0]]), np.array([best[0][1], best[1][1], 6.])
    return zlt1_extremes(r) if b == 'ZLT1' and r['pattern'] != 'C' else (lo, hi)


def box(r):
    """lower corner and side of the box of the true front, as in the catalogue"""
    lo, hi = (np.array([float(x) for x in r[k].split()]) for k in ('front_ideal', 'front_nadir')); return lo, hi - lo


# ---------------------------------------------------------------- hypervolume of the true front
def hv(F, lo, sc): return float(moocore.hypervolume((F - lo) / sc, ref=1.1 * np.ones(F.shape[1])))


def formula(r):
    """closed form, when there is one"""
    b, p, M = r['base'], r['pattern'], int(r['nobj']); ball = {2: math.pi / 4, 3: math.pi / 6, 4: math.pi ** 2 / 32, 5: math.pi ** 2 / 60}; c = p == 'C' or M == 2
    if b.startswith('DTLZ1') and c: return 1.1 ** M - 1 / math.factorial(M)
    if (b.startswith(('DTLZ2', 'DTLZ3', 'DTLZ4')) and c) or b in ('DTLZ5n2', 'WFG6', 'WFG7', 'WFG8', 'WFG9') or (b in ('WFG4', 'WFG5') and c): return 1.1 ** M - ball[M]
    return {'ZDT1': 1.21 - 1 / 3, 'ZDT4': 1.21 - 1 / 3, 'ZDT2': 1.21 - 2 / 3}.get(b, 1.21 - 1 / 6 if b == 'BK1' and p == 'C' else None)


def dominated(r, Q):
    """which points Q (scaled) the front of DTLZ1 or DTLZ3 (M > 3) dominates: the largest admissible value of each position in turn"""
    A = model(r)[1]; lin = r['base'].startswith('DTLZ1'); M = Q.shape[1]; p = np.ones(len(Q))
    for i, a in enumerate(A):
        q = np.clip(Q[:, M - 1 - i] / np.maximum(p, 1e-300), 0, 1); w = q if lin else 2 / np.pi * np.arcsin(q)
        if a[0] == 'L': L = np.sort(1 - a[1] if lin else a[1]); w = L[np.searchsorted(L, w + 1e-12, side='right') - 1]
        p = p * (1 - w if lin else np.cos(np.pi / 2 * w))
    return p <= Q[:, 0]


def true_hv(r, lo, sc, fine=False):
    M = int(r['nobj']); d2 = model(r)[1] is None
    if M > 3:
        v = [np.mean([dominated(r, q * 1.1).mean() for q in np.array_split(qmc.Sobol(M, seed=s).random_base2(23 if fine else 21), 16)]) * 1.1 ** M for s in range(8)]
        return float(np.mean(v)), float(np.std(v) / 8 ** .5)
    N = (2000 if d2 else 20000) if M == 2 else (500 if d2 else 700) * (2 if fine else 1)
    a, b = hv(dense(r, N), lo, sc), hv(dense(r, 2 * N), lo, sc); return 2 * b - a, abs(b - a)     # the error of a grid decreases as 1/N


# ---------------------------------------------------------------- audit
def holes(r, F, lo, sc):
    """largest distance from the front to F, and effective size of F"""
    M = F.shape[1]; f, A = model(r); T = cKDTree((F - lo) / sc); sp = A is None; S = None
    if M > 3: S = random_points(A, 600000); G = f(values(A, S))
    else: G = dense(r, 500 if M == 3 else 2000 if sp else 20000)
    G = (G - lo) / sc; d, i = T.query(G); top = float(d.max())
    h = {2: .001, 3: .006, 4: .03, 5: .06}[M]; t = np.unique(np.floor(G / h).astype(int), axis=0, return_index=True)[1]; w = np.bincount(i[t], minlength=len(F)) / len(t)
    if not sp and any(a[0] == 'C' for a in A):                                     # local search from the worst points
        rng = np.random.default_rng(2)
        if S is None:
            S = random_points(A, 300000); d = T.query((f(values(A, S)) - lo) / sc)[0]
        c = np.array([a[0] == 'C' for a in A]); k = np.argsort(-d)[:300]; S, d = S[k], d[k]; step = .02
        for _ in range(40):
            Q = np.repeat(S, 20, 0); Q[:, c] = np.clip(Q[:, c] + step * rng.standard_normal((len(Q), int(c.sum()))), 0, 1); e = T.query((f(values(A, Q)) - lo) / sc)[0].reshape(len(S), 20)
            b = e.argmax(1); n = np.arange(len(S)); up = e[n, b] > d; S[up] = Q.reshape(len(S), 20, -1)[n, b][up]; d[up] = e[n, b][up]; step *= .8
        top = max(top, float(d.max()))
    return top, float(1 / (w ** 2).sum())


def audit_one(r, fine=True):
    F = load(r['reference_front']); lo, sc = box(r); c = formula(r); T = c or true_hv(r, lo, sc, fine)[0]
    o = [r['base'], r['pattern'], r['instance'], F.shape[1], len(F), f'{hv(F, lo, sc):.6f}', f'{T:.6f}', 'formula' if c else 'numerical', f'{100 * (1 - hv(F, lo, sc) / T):.2f}']
    h, e = holes(r, F, lo, sc); o += [f'{h:.3f}', f'{e:.0f}', 'yes' if 1 - hv(F, lo, sc) / T > LIMIT_DEFICIT or h > LIMIT_HOLE else 'no']
    if r['indicator_reference']:
        I = load(r['indicator_reference']); h, e = holes(r, I, lo, sc); o += [len(I), f'{100 * (1 - hv(I, lo, sc) / T):.2f}', f'{h:.3f}', f'{e:.0f}']
    else: o += [''] * 4
    return o


HEAD = ['base', 'pattern', 'instance', 'nobj', 'vectors', 'hypervolume_reference', 'hypervolume_true', 'source', 'deficit_percent', 'largest_hole', 'effective_size', 'above_limits',
        'indicator_vectors', 'indicator_deficit_percent', 'indicator_largest_hole', 'indicator_effective_size']


def hv_one(r):
    F = load(r['reference_front']); lo, hi = extremes(r); sc = hi - lo; c = formula(r); lo, hi = (np.where(np.abs(x) < 1e-12, 0, x) for x in (lo, hi))
    if r['front_file'] != 'sample': return r['instance'], hv(F, lo, sc), 0., 'complete_front', lo, hi
    v, e = true_hv(r, lo, sc, True); return (r['instance'], c, abs(v - c), 'formula', lo, hi) if c else (r['instance'], v, e, 'numerical', lo, hi)


# ---------------------------------------------------------------- stored sample against evenly spread reference
def validation(r, area, n=200000):
    """points of the front and their weights: uniform in the positions, or weighted by the area of the front"""
    f, A = model(r); rng = np.random.default_rng(11 if area else 12); S = np.stack([rng.random(n) if a[0] == 'C' else rng.choice(a[1], n) for a in A], -1); U = np.stack(values(A, S), -1); F = f(list(U.T))
    if not area: return F, np.full(n, 1 / n)
    J = []
    for i, a in enumerate(A):
        if a[0] == 'C': P, Q = U.copy(), U.copy(); P[:, i] += 1e-6; Q[:, i] -= 1e-6; J.append((f(list(P.T)) - f(list(Q.T))) / 2e-6)
    J = np.stack(J, -1); w = np.sqrt(np.maximum(np.linalg.det(np.einsum('nij,nik->njk', J, J)), 0)); return F, w / w.sum()


def igd_plus(P, w, F):
    P, F = P.astype(np.float32), F.astype(np.float32); d = np.concatenate([np.sqrt((np.maximum(F[None] - q[:, None], 0) ** 2).sum(-1).min(1)) for q in np.array_split(P, 100)]); return float((w * d).sum() / w.sum())


def compare_one(r):
    F = load(r['reference_front']); I = load(r['indicator_reference']) if r['indicator_reference'] else select(r)[1]; lo, sc = box(r); T = float(r['front_hypervolume']); out = []
    for name, R in (('stored', F), ('evenly_spread', I)):
        R = (R - lo) / sc; o = [100 * (1 - float(moocore.hypervolume(R, ref=1.1 * np.ones(R.shape[1]))) / T)]
        for area in (True, False):
            P, w = validation(r, area); P = (P - lo) / sc; d = cKDTree(R).query(P)[0]; q = np.argsort(d); o += [(w * d).sum(), igd_plus(P[:20000], w[:20000], R), d[q][np.searchsorted(np.cumsum(w[q]), .95)], d.max()]
        out.append((name, len(R), o))
    better = all(b < a for a, b in zip(out[0][2], out[1][2])); return [[r['instance'], n, k, f'{o[0]:.3f}'] + [f'{x:.5f}' for x in o[1:]] + ['yes' if (n != 'stored') == better else 'no'] for n, k, o in out]


COMPARE = ['instance', 'reference', 'vectors', 'deficit_percent'] + [m + s for s in ('_area', '_positions') for m in ('igd', 'igd_plus', 'p95', 'largest')] + ['used_for_indicators']


# ---------------------------------------------------------------- evenly spread references
def candidates(r, k=18):
    """about 2^k points of the front: a Sobol sequence in the continuous positions, with extra points at the ends of the intervals,
    for every combination of levels. Returns the positions and the vectors, distinct."""
    f, A = model(r); L = [a[1] for a in A if a[0] == 'L']; nc = len(A) - len(L); comb = np.stack([v.ravel() for v in np.meshgrid(*L, indexing='ij')], -1) if L else np.zeros((1, 0))
    n = 2 ** int(np.ceil(np.log2(2 ** k / len(comb)))); S = [qmc.Sobol(nc, scramble=False).random(n)]
    for j, v in itertools.product(range(nc), (0, 1)): T = S[0][:max(n // 8, 2)].copy(); T[:, j] = v; S.append(T)
    S = np.concatenate(S + [np.array(list(itertools.product((0, 1), repeat=nc)), float)]); U = []; ic = il = 0
    for a in A:
        if a[0] == 'L': U.append(np.repeat(comb[:, il], len(S))); il += 1; continue
        iv = np.array(a[1]); w = np.r_[0, np.cumsum(iv[:, 1] - iv[:, 0])]; s = S[:, ic] * w[-1]; ic += 1; j = np.clip(np.searchsorted(w, s, side='right') - 1, 0, len(iv) - 1)
        U.append(np.tile(np.minimum(iv[j, 0] + s - w[j], iv[j, 1]), len(comb)))
    F = f(U); q = np.sort(np.unique(F.round(13), axis=0, return_index=True)[1]); return np.stack(U, -1)[q], F[q]


def select(r):
    """as many candidates as the stored reference has vectors, starting with the best and the worst value of each objective; each new one is the farthest from those already chosen"""
    N = int(r['front_points']); U, F = candidates(r); G = np.asfortranarray(((F - F.min(0)) / np.ptp(F, axis=0)).astype(np.float32)); d = np.full(len(G), np.inf, np.float32); idx = []

    def add(i):
        idx.append(i); s = (G[:, 0] - G[i, 0]) ** 2
        for j in range(1, G.shape[1]): s += (G[:, j] - G[i, j]) ** 2
        np.minimum(d, s, out=d)
    for j in range(G.shape[1]):
        for v in (F[:, j].argmax(), F[:, j].argmin()):
            if v not in idx: add(int(v))
    while len(idx) < N: add(int(d.argmax()))
    return U[idx], F[idx]


def positions(r, F):
    """position values of vectors of DTLZ1 and DTLZ3 (inverse of f), NaN where the vector does not determine them well (p <= 1e-3)"""
    lin = r['base'].startswith('DTLZ1'); p = np.full(len(F), .5 if lin else 1.); X = []
    for i in range(F.shape[1] - 1):
        with np.errstate(all='ignore'): q = np.where(p > 1e-3, np.clip(F[:, F.shape[1] - 1 - i] / p, 0, 1), np.nan)
        x = 1 - q if lin else 2 / np.pi * np.arcsin(q); X.append(x); p = np.nan_to_num(p * (x if lin else np.cos(np.pi / 2 * x)))
    return X


def check_one(r):
    F = load(r['reference_front']); I = load(r['indicator_reference']); b = r['base']; msg = []; M = I.shape[1]
    msg.append(('as many vectors as the stored sample', len(I) == len(F))); msg.append(('distinct', len(np.unique(I, axis=0)) == len(I))); msg.append(('mutually nondominated in double', bool(moocore.is_nondominated(I).all())))
    msg.append(('attains the ideal and the nadir of the front', bool(max(np.abs(I.min(0) - box(r)[0]).max(), np.abs(I.max(0) - box(r)[0] - box(r)[1]).max()) < 1e-11)))
    if b == 'WFG1':
        f, A = model(r); x = np.interp(-I[:, 2] / 6, -h_wfg1(np.linspace(0, 1, 400001)), np.linspace(0, 1, 400001)); inside = lambda x, a: np.min([np.maximum(np.maximum(p - x, x - q), 0) for p, q in a[1]], axis=0).max()
        a = 1 - np.cos(np.pi / 2 * x); k = a > 1e-3; y = 2 / np.pi * np.arccos(np.clip(1 - I[k, 0] / 2 / a[k], -1, 1)); G = f([x[k], y])
        msg.append(('on the front', bool(np.abs(G - I[k]).max() < 1e-3 and inside(x, A[0]) < 1e-3 and inside(y, A[1]) < 1e-3)))
    else:
        e = np.abs(I.sum(1) - .5).max() if b.startswith('DTLZ1') else np.abs((I ** 2).sum(1) - 1).max(); msg.append(('on the front', bool(e < 1e-12)))
        g = 0
        for x, a in zip(positions(r, I), model(r)[1]):
            if a[0] == 'L': g = max(g, np.nanmax(np.abs(x[:, None] - a[1][None]).min(1)))
        msg.append(('finite positions at their levels', bool(g < 1e-5)))          # near level 1 the inverse sine is ill conditioned
    h0, e0 = holes(r, F, *box(r)); h1, e1 = holes(r, I, *box(r)); msg.append(('smaller holes and larger effective size', h1 < h0 and e1 > e0))
    return r['instance'], len(I), h0, h1, msg


def main():
    global ROOT
    cmd, ROOT = sys.argv[1], sys.argv[2]; C = catalogue(); S = [r for r in C if r['front_file'] == 'sample']
    if cmd == 'select':
        U, F = select(next(r for r in C if r['instance'] == sys.argv[3])); np.savetxt(sys.argv[4], np.c_[U, F], delimiter=',', fmt='%.17g'); return 0
    with Pool(min(4, os.cpu_count())) as p:
        if cmd == 'audit':
            w = csv.writer(open(sys.argv[3], 'w', newline=''), lineterminator='\n'); w.writerow(HEAD); w.writerows(p.imap(audit_one, S)); return 0
        if cmd == 'compare':
            w = csv.writer(open(sys.argv[3], 'w', newline=''), lineterminator='\n'); w.writerow(COMPARE)
            for o in p.imap(compare_one, [r for r in S if int(r['nobj']) > 3 or (r['base'] == 'WFG1' and r['indicator_reference'])]): w.writerows(o)
            return 0
        if cmd == 'hv':
            w = csv.writer(open(sys.argv[3], 'w', newline=''), lineterminator='\n'); w.writerow(['instance', 'hypervolume', 'error_estimate', 'source', 'ideal', 'nadir'])
            for i, v, e, s, a, b in p.imap(hv_one, [r for r in C if r['collection_section'] == 'main'], chunksize=1): w.writerow([i, f'{v:.9f}', f'{e:.1e}', s, ' '.join(f'{x:.15g}' for x in a), ' '.join(f'{x:.15g}' for x in b)])
            return 0
        bad = 0; T = {q['instance']: q for q in csv.DictReader(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'coverage.csv')))}
        for i, n, h0, h1, msg in p.imap(check_one, [r for r in S if r['indicator_reference'] and not r['base'].startswith('DTLZ4')]):
            ok = all(v for _, v in msg); bad += not ok; print(f"{i}: {n} vectors; largest hole {h0:.3f} -> {h1:.3f}; " + '; '.join(f'{a}: {v}' for a, v in msg) + (' -> OK' if ok else ' -> FAIL'))
        for r, (lo, hi) in zip(S, p.imap(extremes, S)):
            a, c = box(r); ok = max(np.abs(lo - a).max(), np.abs(hi - a - c).max()) < 1e-8; bad += not ok
            if not ok: print('ideal or nadir differs:', r['instance'], lo, hi)
        for r, o in zip(S, p.imap(partial(audit_one, fine=False), S)):
            t = T[r['instance']]; ok = [str(x) for x in o] == [t[k] for k in HEAD] or all(abs(float(x) - float(t[k])) <= (.02 if 'percent' in k else .002 if 'hole' in k else 2e-4 if 'hyper' in k else 60) if re.fullmatch(r'-?[\d.]+', str(x)) else str(x) == t[k] for k, x in zip(HEAD, o))
            ok &= (o[11] == 'no') or bool(r['indicator_reference']); bad += not ok
            if not ok: print('coverage.csv differs:', o)
            H = r['front_hypervolume']
            if H and abs(float(H) - float(o[6])) > 3e-4: bad += 1; print('catalogue hypervolume differs:', r['instance'], H, o[6])
    print(f'RESULT: {len(S)} sampled references, {bad} failure(s)'); return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
