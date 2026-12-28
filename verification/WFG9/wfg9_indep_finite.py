"""Independent check of the finite WFG9 fronts (D, K, DK). Does not import the generator or wfg_ampl.py.
Inputs: the node values decoded by the public wrapper (wfg9_finite_export.m) and the stored fronts.
Usage: python3 wfg9_indep_finite.py <module dir> <export dir>

1. Formula: WFG9 written again from WFG9.mod (b_param with u_i = mean of the later variables, s_decept on the positions,
   s_multi on the distances, r_nonsep with the next element cyclically); on 2000 Halton decision vectors it must reproduce
   the wrapper (<= 1e-11: the double evaluation of WFG9 has errors up to ~3e-12, docs/REFERENCE_FRONTS.md).
2. Every decision vector is covered: g depends only on the distances, x on them only through sigma_d = y5 + ... + y8
   (checked through the wrapper in the export), so for each sigma_d class only the smallest g matters; all m^4 positions
   are evaluated for every class. The class of smallest g (g*) is efficient (norm argument). A candidate
   P = S h(x) + g (1,1,1) is strictly dominated by that class if g - g* - d_inf(S h(x), R) > 1e-9 (no octant cut here);
   the others are filtered: first a sweep removes the candidates dominated with margin > 1e-9 in every objective (sound,
   see below), then brute force with tolerance 1e-9 on each comparison, every comparison with a component within 1e-9
   decided again in 50 digits from the decoded values. The front vectors are then evaluated in 50 digits and must equal the
   stored front up to 1e-11: the stored vectors are exact at the rational node values, the decoded nodes are their doubles,
   and the conditioning of WFG9 turns that rounding (1e-17) into differences up to ~2e-12.
   Sweep soundness: if a kept i were dominated by a removed j, the chain of removals from j ends at a kept k with
   k < i - 1e-9 in every objective, which the brute force finds.
All three instances are required; any failure exits with code 1."""
import sys, os, itertools
import numpy as np
import mpmath as mp
from scipy.spatial import cKDTree
mp.mp.dps = 50

root, ex = sys.argv[1], sys.argv[2]; SV = np.array([2.0, 4.0, 6.0]); ETA = 1e-9; TOL = 1e-12; TOLCMP = 1e-11


def expo(u):
    return np.where(u <= 0.5, 0.02 + 1.96 * u, 98.0 * u - 48.0)


def decept(t):          # s_decept(t; 0.35, 0.001, 0.05), written piecewise
    t = np.asarray(t, float); d = np.abs(t - 0.35)
    return np.where(d <= 0.001, d / 0.001, np.where(t < 0.35, 1 - 0.95 * (0.349 - t) / 0.349, 1 - 0.95 * (t - 0.351) / 0.649))


def multi(t):           # s_multi(t; 30, 95, 0.35)
    q = np.abs(t - 0.35) / np.where(t < 0.35, 0.7, 1.3)
    return (1 + np.cos(122 * np.pi * (0.5 - q)) + 380 * q ** 2) / 97


def r2(a, b):
    return (a + b + 2 * np.abs(a - b)) / 3


def gdist(Yd):
    t = [np.where(Yd[:, j] > 0, Yd[:, j] ** expo(Yd[:, j + 1:].mean(1)), 0.0) for j in range(3)] + [Yd[:, 3]]
    q = np.stack([multi(v) for v in t], 1); s = q.sum(1)
    for j in range(4):
        for k in (1, 2, 3):
            s = s + np.abs(q[:, j] - q[:, (j + k) % 4])
    return s / 10


def sph_pos(Yp, sig):
    y1, y2, y3, y4 = Yp.T
    pw = lambda y, u: np.where(y > 0, y ** expo(u), 0.0)
    p = [decept(pw(y1, (y2 + y3 + y4 + sig) / 7)), decept(pw(y2, (y3 + y4 + sig) / 6)), decept(pw(y3, (y4 + sig) / 5)), decept(pw(y4, sig / 4))]
    a, b = np.pi * r2(p[0], p[1]) / 2, np.pi * r2(p[2], p[3]) / 2
    return SV * np.stack([np.sin(a) * np.sin(b), np.sin(a) * np.cos(b), np.cos(a)], -1)


def F_full(Y):
    return sph_pos(Y[:, :4], Y[:, 4:].sum(1)) + gdist(Y[:, 4:])[:, None]


def F_mp(y):
    """50-digit F of one decision vector y (the decoded doubles taken as exact)"""
    Y = [mp.mpf(float(v)) for v in y]; t = []
    for i in range(7):
        u = sum(Y[i + 1:]) / (8 - i - 1)
        e = (mp.mpf('0.02') + mp.mpf('1.96') * u) if u <= mp.mpf('0.5') else 98 * u - 48
        t.append(Y[i] ** e if Y[i] > 0 else mp.mpf(0))
    t.append(Y[7])
    def dec(v):
        d = abs(v - mp.mpf('0.35'))
        if d <= mp.mpf('0.001'):
            return d / mp.mpf('0.001')
        return 1 - mp.mpf('0.95') * ((mp.mpf('0.349') - v) / mp.mpf('0.349') if v < mp.mpf('0.35') else (v - mp.mpf('0.351')) / mp.mpf('0.649'))
    def mul(v):
        q = abs(v - mp.mpf('0.35')) / (mp.mpf('0.7') if v < mp.mpf('0.35') else mp.mpf('1.3'))
        return (1 + mp.cospi(122 * (mp.mpf('0.5') - q)) + 380 * q ** 2) / 97
    p = [dec(v) for v in t[:4]]; q = [mul(v) for v in t[4:]]
    rr = lambda a, b: (a + b + 2 * abs(a - b)) / 3
    x1, x2 = rr(p[0], p[1]), rr(p[2], p[3])
    g = (sum(q) + sum(abs(q[j] - q[(j + k) % 4]) for j in range(4) for k in (1, 2, 3))) / 10
    return [g + 2 * mp.sinpi(x1 / 2) * mp.sinpi(x2 / 2), g + 4 * mp.sinpi(x1 / 2) * mp.cospi(x2 / 2), g + 6 * mp.cospi(x1 / 2)]


def g_mp(yd):
    """50-digit g of one distance vector"""
    Y = [mp.mpf(float(v)) for v in yd]; t = []
    for i in range(3):
        u = sum(Y[i + 1:]) / (4 - i - 1)
        e = (mp.mpf('0.02') + mp.mpf('1.96') * u) if u <= mp.mpf('0.5') else 98 * u - 48
        t.append(Y[i] ** e if Y[i] > 0 else mp.mpf(0))
    t.append(Y[3])
    def mul(v):
        q = abs(v - mp.mpf('0.35')) / (mp.mpf('0.7') if v < mp.mpf('0.35') else mp.mpf('1.3'))
        return (1 + mp.cospi(122 * (mp.mpf('0.5') - q)) + 380 * q ** 2) / 97
    q = [mul(v) for v in t]
    return (sum(q) + sum(abs(q[j] - q[(j + k) % 4]) for j in range(4) for k in (1, 2, 3))) / 10


def sweep_margin(C, eta):
    """kept mask: no j with C_j < C_i - eta in all objectives (order in f1, Fenwick tree of prefix minima of f3 over f2)"""
    N = len(C); f2 = np.unique(C[:, 1]); pos = np.searchsorted(f2, C[:, 1]) + 1; M = len(f2)
    fen = np.full(M + 1, np.inf); kept = np.ones(N, bool)
    pts = np.argsort(C[:, 0]); qs = np.argsort(C[:, 0] - eta); ip = 0
    for i in qs:
        while ip < N and C[pts[ip], 0] < C[i, 0] - eta:
            j = pts[ip]; k = pos[j]
            while k <= M:
                fen[k] = min(fen[k], C[j, 2]); k += k & -k
            ip += 1
        k = int(np.searchsorted(f2, C[i, 1] - eta)); mn = np.inf
        while k > 0:
            mn = min(mn, fen[k]); k -= k & -k
        kept[i] = not (mn < C[i, 2] - eta)
    return kept


def cluster(F):
    par = np.arange(len(F))
    def find(i):
        while par[i] != i:
            par[i] = par[par[i]]; i = par[i]
        return i
    for a, b in cKDTree(F).query_pairs(TOL, p=np.inf, output_type='ndarray'):
        ra, rb = find(a), find(b)
        if ra != rb: par[max(ra, rb)] = min(ra, rb)
    return F[np.unique([find(i) for i in range(len(F))])]


failures = []
# self-test of the sweep against brute force
rng = np.random.default_rng(7); T = rng.random((2000, 3)); ref = np.array([not (T < T[i] - 0.02).all(1).any() for i in range(len(T))])
if not (sweep_margin(T, 0.02) == ref).all():
    failures.append('sweep self-test failed')
for inst in ['wfg9_d_8D', 'wfg9_dk_8D', 'wfg9_k_8D']:
    fpath = os.path.join(root, 'reference_fronts', inst + '_front.csv'); npath = os.path.join(ex, inst + '_nodes.csv')
    if not (os.path.exists(fpath) and os.path.exists(npath)):
        failures.append(f'{inst}: front or export missing'); print(failures[-1]); continue
    Ynod = np.loadtxt(npath, delimiter=','); m = Ynod.shape[1]
    Smp = np.loadtxt(os.path.join(ex, inst + '_sample.csv'), delimiter=',')
    Z = Smp[:, :8].astype(int) - 1; Ys = np.array([[Ynod[i, Z[r, i]] for i in range(8)] for r in range(len(Z))])
    ferr = np.abs(F_full(Ys) - Smp[:, 8:]).max()
    D = np.array(list(itertools.product(range(m), repeat=4)))
    yd = np.stack([Ynod[4 + j, D[:, j]] for j in range(4)], 1)
    sig = yd.sum(1); g = gdist(yd)
    o = np.argsort(sig); ss = sig[o]; brk = np.flatnonzero(np.diff(ss) > 1e-12)
    gaps = np.diff(ss)[np.diff(ss) > 1e-12]; mingap = gaps.min()
    starts = np.concatenate([[0], brk + 1]); ends = np.concatenate([brk + 1, [len(ss)]])
    classes = []
    for s, e in zip(starts, ends):
        ks = o[s:e]; gm = g[ks].min(); best = None
        for k in ks[g[ks] <= gm + ETA]:                  # near-minimal g within the class decided in 50 digits
            gk = g_mp(yd[k])
            if best is None or gk < best[0]:
                best = (gk, k)
        classes.append((ss[s], float(best[0]), yd[best[1]]))
    Yp = np.array(list(itertools.product(range(m), repeat=4)))
    Yp = np.stack([Ynod[i, Yp[:, i]] for i in range(4)], 1)
    k0 = int(np.argmin([c[1] for c in classes])); sig0, g0, yd0 = classes[k0]
    R = sph_pos(Yp, sig0); tree = cKDTree(R)
    surv = []; prov = [(k0, k) for k in range(len(R))]
    for c, (s, gm, _) in enumerate(classes):
        if c == k0:
            continue
        H = sph_pos(Yp, s); bound = gm - g0 - ETA
        if bound > 0:
            d, _ = tree.query(H, p=np.inf, distance_upper_bound=bound)
            keep = np.flatnonzero(~(d < bound))
        else:
            keep = np.arange(len(H))
        if keep.size:
            surv.append(H[keep] + gm); prov += [(c, int(k)) for k in keep]
    C0 = np.vstack([R + g0] + surv); kept = sweep_margin(C0, ETA); idx = np.flatnonzero(kept)
    C = C0[idx]; prov = [prov[i] for i in idx]
    N = len(C); nd = np.ones(N, bool); close = 0; cache = {}
    def Fx(i):
        if i not in cache:
            c, k = prov[i]; cache[i] = F_mp(list(Yp[k]) + list(classes[c][2]))
        return cache[i]
    for st in range(0, N, 50):
        A = C[st:st + 50]; worse = np.zeros((len(A), N), bool); better = np.zeros((len(A), N), bool)
        amb = np.zeros((len(A), N), bool)
        for j in range(3):
            dlt = C[None, :, j] - A[:, None, j]; worse |= dlt > ETA; better |= dlt < -ETA
            amb |= np.abs(dlt) <= ETA
        sure = ~worse & better & ~amb
        for a in range(len(A)):
            i = st + a
            if sure[a].any():
                nd[i] = False; continue
            for j in np.flatnonzero(~worse[a] & amb[a]):
                if j == i:
                    continue
                close += 1
                fi, fj = Fx(i), Fx(j)
                if all(fj[t] <= fi[t] for t in range(3)) and any(fj[t] < fi[t] for t in range(3)):
                    nd[i] = False; break
    # the front vectors in 50 digits (the double values carry the ~3e-12 evaluation error of WFG9)
    mine = cluster(np.array([[float(v) for v in Fx(i)] for i in np.flatnonzero(nd)])); stored = cluster(np.loadtxt(fpath, delimiter=','))
    d1 = cKDTree(stored).query(mine, p=np.inf)[0].max(); d2 = cKDTree(mine).query(stored, p=np.inf)[0].max()
    same = len(mine) == len(stored) and max(d1, d2) <= TOLCMP
    print(f'{inst}: formula vs wrapper {ferr:.1e}; {len(classes)} sigma_d classes (min gap {mingap:.1e}); reference class g* = {g0:.6g}; '
          f'{len(C0) - len(R)} survivors + {len(R)} reference candidates, {len(C)} after the sweep; front {len(mine)} clusters vs stored '
          f'{len(stored)} clusters (max distance {max(d1, d2):.1e}); identical: {same}; near comparisons decided in 50 digits: {close}')
    if ferr > 1e-11: failures.append(f'{inst}: formula does not reproduce the wrapper')
    if not mingap > 1e3 * ETA: failures.append(f'{inst}: sigma classes not separated')
    if not same: failures.append(f'{inst}: stored front differs')
if failures:
    print('FAIL:', len(failures), 'problem(s)'); [print('  ' + f) for f in failures]; sys.exit(1)
print('PASS: all 3 finite WFG9 instances')
