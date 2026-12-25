"""Independent check of the finite WFG8 fronts (D, K, DK). Does not import the generator or wfg_ampl.py.
Inputs: node values decoded by the public wrapper (wfg8_finite_export.m) and the stored fronts.
Usage: python3 wfg8_indep_finite.py <module dir> <export dir>
1. Formula: WFG8 written again from WFG8.mod must reproduce the wrapper on 2000 Halton decision vectors (<= 1e-12).
2. Every decision vector is covered: x depends only on the positions, g on the positions only through their sum sigma
   (checked through the wrapper in the export); for each sigma class G(sigma) = min of g over ALL m^4 distance vectors
   (double; candidates within 1e-9 re-evaluated in 50 digits). Each of the m^4 position vectors gives S h(x) + G (1,1,1);
   brute-force nondominance, every comparison with a component within 1e-9 decided again in 50 digits. The result must
   equal the stored front (up to 1e-12). All three instances are required; any failure exits with code 1."""
import sys, os, itertools
import numpy as np
import mpmath as mp
from scipy.spatial import cKDTree
mp.mp.dps = 50
root, ex = sys.argv[1], sys.argv[2]; SV = np.array([2.0, 4.0, 6.0]); ETA = 1e-9; TOL = 1e-12
e_np = lambda u: np.where(u <= 0.5, 0.02 + 1.96 * u, 98.0 * u - 48.0)
sl_np = lambda t: np.abs(t - 0.35) / np.where(t < 0.35, 0.35, 0.65)


def F_full(Y):
    acc = Y[:, :4].sum(1); g = np.zeros(len(Y))
    for j in range(4, 8):
        u = acc / j; t = np.where(Y[:, j] > 0, Y[:, j] ** e_np(u), 0.0); g += sl_np(t); acc = acc + Y[:, j]
    g /= 4; a, b = np.pi * (Y[:, 0] + Y[:, 1]) / 4, np.pi * (Y[:, 2] + Y[:, 3]) / 4
    return g[:, None] + SV * np.stack([np.sin(a) * np.sin(b), np.sin(a) * np.cos(b), np.cos(a)], -1)


def g_mp(sig, yd):
    acc = mp.mpf(float(sig)); g = 0
    for j in range(4):
        u = acc / (4 + j); e = (mp.mpf('0.02') + mp.mpf('1.96') * u) if u <= mp.mpf('0.5') else 98 * u - 48
        y = mp.mpf(float(yd[j])); t = y ** e if y > 0 else mp.mpf(0)
        g += abs(t - mp.mpf('0.35')) / (mp.mpf('0.35') if t < mp.mpf('0.35') else mp.mpf('0.65')); acc += y
    return g / 4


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
for inst in ['wfg8_d_8D', 'wfg8_dk_8D', 'wfg8_k_8D']:
    fpath = os.path.join(root, 'reference_fronts', inst + '_front.csv'); npath = os.path.join(ex, inst + '_nodes.csv')
    if not (os.path.exists(fpath) and os.path.exists(npath)):
        failures.append(f'{inst}: front or export missing'); print(failures[-1]); continue
    Yn = np.loadtxt(npath, delimiter=','); m = Yn.shape[1]
    Smp = np.loadtxt(os.path.join(ex, inst + '_sample.csv'), delimiter=',')
    Z = Smp[:, :8].astype(int) - 1; Ys = np.array([[Yn[i, Z[r, i]] for i in range(8)] for r in range(len(Z))])
    ferr = np.abs(F_full(Ys) - Smp[:, 8:]).max()
    P = np.array(list(itertools.product(range(m), repeat=4))); Yp = np.stack([Yn[i, P[:, i]] for i in range(4)], 1)
    sig = Yp.sum(1); us = np.unique(np.round(sig, 12))
    D = np.array(list(itertools.product(range(m), repeat=4))); Yd = np.stack([Yn[4 + j, D[:, j]] for j in range(4)], 1)
    Gs = {}
    for s in us:
        acc = np.full(len(D), s); g = np.zeros(len(D))
        for j in range(4):
            u = acc / (4 + j); t = np.where(Yd[:, j] > 0, Yd[:, j] ** e_np(u), 0.0); g += sl_np(t); acc = acc + Yd[:, j]
        g /= 4; gmin = g.min()
        Gs[s] = min(g_mp(s, Yd[k]) for k in np.flatnonzero(g <= gmin + ETA))
    Gp = [Gs[v] for v in np.round(sig, 12)]
    a, b = np.pi * (Yp[:, 0] + Yp[:, 1]) / 4, np.pi * (Yp[:, 2] + Yp[:, 3]) / 4
    C = SV * np.stack([np.sin(a) * np.sin(b), np.sin(a) * np.cos(b), np.cos(a)], -1) + np.array([float(v) for v in Gp])[:, None]
    cache = {}
    def Fx(i):
        if i not in cache:
            A_ = (mp.mpf(float(Yp[i, 0])) + mp.mpf(float(Yp[i, 1]))) / 4; B_ = (mp.mpf(float(Yp[i, 2])) + mp.mpf(float(Yp[i, 3]))) / 4
            cache[i] = [Gp[i] + 2 * mp.sinpi(A_) * mp.sinpi(B_), Gp[i] + 4 * mp.sinpi(A_) * mp.cospi(B_), Gp[i] + 6 * mp.cospi(A_)]
        return cache[i]
    N = len(C); nd = np.ones(N, bool); near = 0
    for st in range(0, N, 100):
        A = C[st:st + 100]; worse = np.zeros((len(A), N), bool); better = np.zeros((len(A), N), bool); amb = np.zeros((len(A), N), bool)
        for j in range(3):
            d = C[None, :, j] - A[:, None, j]; worse |= d > ETA; better |= d < -ETA; amb |= np.abs(d) <= ETA
        sure = ~worse & better & ~amb
        for k in range(len(A)):
            i = st + k
            if sure[k].any():
                nd[i] = False; continue
            for j in np.flatnonzero(~worse[k] & amb[k]):
                if j == i:
                    continue
                if np.abs(C[j] - C[i]).max() <= TOL:
                    continue                                    # same vector (cluster)
                near += 1; fi, fj = Fx(i), Fx(j)
                if all(fj[t] <= fi[t] for t in range(3)) and any(fj[t] < fi[t] for t in range(3)):
                    nd[i] = False; break
    mine = cluster(C[nd]); stored = cluster(np.loadtxt(fpath, delimiter=',', ndmin=2))
    d1 = cKDTree(stored).query(mine, p=np.inf)[0].max(); d2 = cKDTree(mine).query(stored, p=np.inf)[0].max()
    same = len(mine) == len(stored) and max(d1, d2) <= TOL
    print(f'{inst}: formula vs wrapper {ferr:.1e}; {len(us)} position sums; G in [{min(float(v) for v in Gs.values()):.4g}, '
          f'{max(float(v) for v in Gs.values()):.4g}]; front {len(mine)} vs stored {len(stored)}; identical: {same}; near decisions in 50 digits: {near}')
    if ferr > 1e-12: failures.append(f'{inst}: formula does not reproduce the wrapper')
    if not same: failures.append(f'{inst}: stored front differs')
if failures:
    print('FAIL:', len(failures), 'problem(s)'); [print('  ' + f) for f in failures]; sys.exit(1)
print('PASS: all 3 finite WFG8 instances')
