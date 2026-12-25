"""Regression checks of the NUMERICAL WFG9 references CD, CK, CDK (complementary section). Not a certificate.
Does not import the generator. Inputs: stored fronts, the module catalogue (types) and the node values of the finite
coordinates decoded by the public wrapper (wfg9_nodes_export.m).  Usage: python3 wfg9_check_mixed.py <module dir> <export dir>
(a) structured random search (reserved seed 9100000), independent of the generator's grids: 300 random sigma_d values;
    for each, G~(sigma) = min g over the distance vectors with that sum (finite nodes enumerated, the continuous
    coordinates on a random set of 4000 values per node combination, best value refined by golden section); 4000 random
    position vectors (finite nodes random; continuous positions from a random p, 30 % of them in [0, 0.05], and a random
    preimage branch of s_decept, set backwards from y4): the points S h(x) + G~ (1,1,1) must not dominate any stored point
    by more than 1e-9 in every objective;
(b) no stored point is dominated by any of 20 000 Halton decision vectors of the instance (reserved index range);
(c) the stored points are mutually nondominated.
Exit 1 if (a), (b) or (c) fails."""
import sys, os, csv, itertools
import numpy as np
root, ex = sys.argv[1], sys.argv[2]; SV = np.array([2.0, 4.0, 6.0]); ETA = 1e-9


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


def pre(p, br):
    """preimage t of s_decept(t) = p on branch br (0, 1 narrow -/+, 2, 3 wide -/+); nan if not valid"""
    t = np.select([br == 0, br == 1, br == 2, br == 3],
                  [0.35 - 0.001 * p, 0.35 + 0.001 * p, 0.349 - (1 - p) * 0.349 / 0.95, 0.351 + (1 - p) * 0.649 / 0.95])
    return np.where((br >= 2) & (p < 0.05), np.nan, t)


def halton(i, b):
    f, r = 1.0, 0.0
    while i > 0:
        f /= b; r += f * (i % b); i //= b
    return r


def dominated_by(Fs, P, eta):
    """mask over the stored points Fs: some P_j < Fs_i - eta in every objective (sweep in f1, Fenwick of min f3 over f2)"""
    f2 = np.unique(P[:, 1]); pos = np.searchsorted(f2, P[:, 1]) + 1; M = len(f2); fen = np.full(M + 1, np.inf)
    pts = np.argsort(P[:, 0]); qs = np.argsort(Fs[:, 0]); ip = 0; out = np.zeros(len(Fs), bool); N = len(P)
    for i in qs:
        while ip < N and P[pts[ip], 0] < Fs[i, 0] - eta:
            j = pts[ip]; k = pos[j]
            while k <= M:
                if P[j, 2] < fen[k]: fen[k] = P[j, 2]
                k += k & -k
            ip += 1
        k = int(np.searchsorted(f2, Fs[i, 1] - eta)); mn = np.inf
        while k > 0:
            if fen[k] < mn: mn = fen[k]
            k -= k & -k
        out[i] = mn < Fs[i, 2] - eta
    return out


cat = {r['instance']: r for r in csv.DictReader(open(os.path.join(root, 'catalogue.csv')))}
fails = []; rng = np.random.default_rng(9100000)
for inst in ['wfg9_cd_8D', 'wfg9_ck_8D', 'wfg9_cdk_8D']:
    fpath = os.path.join(root, 'reference_fronts', inst + '_front.csv'); npath = os.path.join(ex, inst + '_nodes.csv')
    if not (os.path.exists(fpath) and os.path.exists(npath) and inst in cat):
        fails.append(inst + ': missing input'); print(fails[-1]); continue
    F = np.loadtxt(fpath, delimiter=','); types = cat[inst]['types']; Yn = np.loadtxt(npath, delimiter=','); m = Yn.shape[1]
    dt = types[4:]; fin = [j for j in range(4) if dt[j] != 'C']; con = [j for j in range(4) if dt[j] == 'C']
    lo = sum(Yn[4 + j].min() for j in fin); hi = sum(Yn[4 + j].max() for j in fin) + len(con)
    combos = np.array(list(itertools.product(range(m), repeat=len(fin))))
    pts = []; Gt = []
    for s in rng.uniform(lo, hi, 300):
        base = np.zeros((len(combos), 4))
        for k, j in enumerate(fin):
            base[:, j] = Yn[4 + j, combos[:, k]]
        rest = s - base.sum(1)
        if len(con) == 1:
            ok = (rest >= 0) & (rest <= 1); Y = base[ok].copy(); Y[:, con[0]] = rest[ok]
            best = gdist(Y).min() if ok.any() else np.inf
        else:
            a_, b_ = np.maximum(0, rest - 1), np.minimum(1, rest); ok = np.flatnonzero(a_ <= b_); best = np.inf
            if ok.size:
                v = a_[ok, None] + (b_ - a_)[ok, None] * np.concatenate([rng.random((len(ok), 4000)), np.zeros((len(ok), 1)), np.ones((len(ok), 1))], 1)
                Y = np.repeat(base[ok][:, None, :], v.shape[1], 1); Y[:, :, con[1]] = v; Y[:, :, con[0]] = rest[ok, None] - v
                gv = gdist(Y.reshape(-1, 4)).reshape(v.shape); best = gv.min()
                for flat in np.argsort(gv, axis=None)[:3]:                # golden-section refinement of the 3 best
                    r_, c_ = np.unravel_index(flat, gv.shape); cb = ok[r_]; q0 = v[r_, c_]
                    lo_, hi_ = max(a_[cb], q0 - 1e-3), min(b_[cb], q0 + 1e-3); gr = (5 ** 0.5 - 1) / 2
                    def f(q, cb=cb):
                        Y1 = base[cb].copy(); Y1[con[1]] = q; Y1[con[0]] = rest[cb] - q; return gdist(Y1[None, :])[0]
                    c1, c2 = hi_ - gr * (hi_ - lo_), lo_ + gr * (hi_ - lo_); f1, f2 = f(c1), f(c2)
                    for _ in range(40):
                        if f1 < f2: hi_, c2, f2 = c2, c1, f1; c1 = hi_ - gr * (hi_ - lo_); f1 = f(c1)
                        else: lo_, c1, f1 = c1, c2, f2; c2 = lo_ + gr * (hi_ - lo_); f2 = f(c2)
                    best = min(best, f1, f2)
        if not np.isfinite(best):
            continue
        Yp = np.zeros((4000, 4))
        for i in (3, 2, 1, 0):
            if types[i] != 'C':
                Yp[:, i] = Yn[i, rng.integers(0, m, 4000)]
            else:
                p = np.where(rng.random(4000) < 0.3, rng.uniform(0, 0.05, 4000), rng.random(4000))
                br = np.where(p < 0.05, rng.integers(0, 2, 4000), rng.integers(0, 4, 4000))
                u = (Yp[:, i + 1:].sum(1) + s) / (7 - i); Yp[:, i] = pre(p, br) ** (1 / expo(u))
        pts.append(sph_pos(Yp, s) + best); Gt.append(best)
    P = np.vstack(pts); dom_a = dominated_by(F, P, ETA)
    Hd = np.array([[halton(9100000 + i, p) for p in (2, 3, 5, 7, 11, 13, 17, 19)] for i in range(1, 20001)]); Y = Hd.copy()
    for j in range(8):
        if types[j] != 'C':
            Y[:, j] = Yn[j, np.minimum((Hd[:, j] * m).astype(int), m - 1)]
    dom_b = dominated_by(F, F_full(Y), 0.0); dself = 0
    for s0 in range(0, len(F), 200):
        A = F[s0:s0 + 200]; D = F[None, :, :] - A[:, None, :]; dself += int(((D <= 0).all(2) & (D < 0).any(2)).any(1).sum())
    print(f'{inst}: {len(F)} stored points; (a) {len(Gt)} random sigma_d values, G~ in [{min(Gt):.4g}, {max(Gt):.4g}], {len(P)} points: '
          f'stored points dominated {int(dom_a.sum())}; (b) dominated by reserved Halton decision vectors: {int(dom_b.sum())}; '
          f'(c) dominated by another stored point: {dself}')
    if dom_a.any() or dom_b.any() or dself: fails.append(inst)
if fails:
    print('FAIL:', fails); sys.exit(1)
print('PASS (regression only): 3 numerical WFG9 references')
