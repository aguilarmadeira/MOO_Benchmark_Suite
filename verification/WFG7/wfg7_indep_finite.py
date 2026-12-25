"""Independent check of the finite WFG7 fronts (D, K, DK). Does not import the generator or wfg_ampl.py.
Inputs: the node values decoded by the public wrapper (wfg7_finite_export.m) and the stored fronts.
Usage: python3 wfg7_indep_finite.py <module dir> <export dir>

1. Formula: WFG7 written again from WFG7.mod; on 2000 Halton decision vectors it must reproduce the wrapper (<= 1e-12).
2. Every decision vector is covered: distances enter x only through sigma = y5 + ... + y8 (checked through the wrapper
   in the export), so for each sigma class only the smallest g matters; all m^4 positions are evaluated for every class.
   G0 (g = 0) is efficient (norm argument). A candidate P = S h(x) + g (1,1,1) is strictly dominated by a G0 point if
   g - d_inf(S h(x), G0) > 1e-9; the others and G0 are filtered by brute force (tolerance 1e-9 on each comparison;
   every comparison with a component within 1e-9, exact double ties included, is decided again in 50 digits from the
   decoded values: some distinct efficient vectors differ by 1e-16 to 1e-13 in one component, e.g. next to the vertex (0, 0, 6)). The result must equal the stored front up to 1e-12 (vectors closer than
   1e-12 are clustered on both sides: some distinct efficient vectors are 6e-15 apart).
All three instances are required; any failure exits with code 1."""
import sys, os, itertools
import numpy as np
import mpmath as mp
from scipy.spatial import cKDTree
mp.mp.dps = 50

root, ex = sys.argv[1], sys.argv[2]; SV = np.array([2.0, 4.0, 6.0]); ETA = 1e-9; TOL = 1e-12


def expo(u):
    return np.where(u <= 0.5, 0.02 + 1.96 * u, 98.0 * u - 48.0)


def F_full(Y):
    T = np.empty((len(Y), 4))
    for i in range(4):
        u = Y[:, i + 1:].mean(1); T[:, i] = np.where(Y[:, i] > 0, Y[:, i] ** expo(u), 0.0)
    g = (np.abs(Y[:, 4:] - 0.35) / np.where(Y[:, 4:] < 0.35, 0.35, 0.65)).mean(1)
    a, b = np.pi * (T[:, 0] + T[:, 1]) / 4, np.pi * (T[:, 2] + T[:, 3]) / 4
    return g[:, None] + SV * np.stack([np.sin(a) * np.sin(b), np.sin(a) * np.cos(b), np.cos(a)], -1)


def sph_pos(Yp, sig):
    y1, y2, y3, y4 = Yp.T
    t4 = np.where(y4 > 0, y4 ** expo(sig / 4), 0); t3 = np.where(y3 > 0, y3 ** expo((y4 + sig) / 5), 0)
    t2 = np.where(y2 > 0, y2 ** expo((y3 + y4 + sig) / 6), 0); t1 = np.where(y1 > 0, y1 ** expo((y2 + y3 + y4 + sig) / 7), 0)
    a, b = np.pi * (t1 + t2) / 4, np.pi * (t3 + t4) / 4
    return SV * np.stack([np.sin(a) * np.sin(b), np.sin(a) * np.cos(b), np.cos(a)], -1)


def F_mp(y):
    """50-digit F of one decision vector y (the decoded doubles taken as exact)"""
    Y = [mp.mpf(float(v)) for v in y]; t = []
    for i in range(4):
        u = sum(Y[i + 1:]) / (8 - i - 1)
        e = (mp.mpf('0.02') + mp.mpf('1.96') * u) if u <= mp.mpf('0.5') else 98 * u - 48
        t.append(Y[i] ** e if Y[i] > 0 else mp.mpf(0))
    g = sum(abs(v - mp.mpf('0.35')) / (mp.mpf('0.35') if v < mp.mpf('0.35') else mp.mpf('0.65')) for v in Y[4:]) / 4
    a, b = (t[0] + t[1]) / 4, (t[2] + t[3]) / 4
    return [g + 2 * mp.sinpi(a) * mp.sinpi(b), g + 4 * mp.sinpi(a) * mp.cospi(b), g + 6 * mp.cospi(a)]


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
for inst in ['wfg7_d_8D', 'wfg7_dk_8D', 'wfg7_k_8D']:
    fpath = os.path.join(root, 'reference_fronts', inst + '_front.csv'); npath = os.path.join(ex, inst + '_nodes.csv')
    if not (os.path.exists(fpath) and os.path.exists(npath)):
        failures.append(f'{inst}: front or export missing'); print(failures[-1]); continue
    Ynod = np.loadtxt(npath, delimiter=','); m = Ynod.shape[1]
    Smp = np.loadtxt(os.path.join(ex, inst + '_sample.csv'), delimiter=',')
    Z = Smp[:, :8].astype(int) - 1; Ys = np.array([[Ynod[i, Z[r, i]] for i in range(8)] for r in range(len(Z))])
    ferr = np.abs(F_full(Ys) - Smp[:, 8:]).max()
    # sigma classes from the decoded distance nodes (labels -> y; a permutation of the same values in K)
    D = np.array(list(itertools.product(range(m), repeat=4)))
    yd = np.stack([Ynod[4 + j, D[:, j]] for j in range(4)], 1)
    sig = yd.sum(1); g = (np.abs(yd - 0.35) / np.where(yd < 0.35, 0.35, 0.65)).mean(1)
    o = np.argsort(sig); ss = sig[o]; brk = np.flatnonzero(np.diff(ss) > 1e-12)
    gaps = np.diff(ss)[np.diff(ss) > 1e-12]; mingap = gaps.min()
    starts = np.concatenate([[0], brk + 1]); ends = np.concatenate([brk + 1, [len(ss)]])
    classes = []
    for s, e in zip(starts, ends):
        k = o[s:e][np.argmin(g[o[s:e]])]; classes.append((ss[s], g[k], yd[k]))     # sigma, g_min, a realising distance vector
    Yp = np.array(list(itertools.product(range(m), repeat=4)))
    Yp = np.stack([Ynod[i, Yp[:, i]] for i in range(4)], 1)
    k0 = int(np.argmin([abs(c[0] - 1.4) for c in classes])); sig0, g0, yd0 = classes[k0]
    G0 = sph_pos(Yp, sig0); tree = cKDTree(G0)
    surv = []; prov = [(k0, k) for k in range(len(G0))]
    for c, (s, gm, _) in enumerate(classes):
        if c == k0:
            continue
        H = sph_pos(Yp, s); d, _ = tree.query(H, p=np.inf, distance_upper_bound=gm + 1.0)
        keep = np.flatnonzero(gm - d <= ETA)
        if keep.size:
            surv.append(H[keep] + gm); prov += [(c, int(k)) for k in keep]
    C = np.vstack([G0] + surv); N = len(C); nd = np.ones(N, bool); close = 0; cache = {}
    def Fx(i):
        if i not in cache:
            c, k = prov[i]; cache[i] = F_mp(list(Yp[k]) + list(classes[c][2]))
        return cache[i]
    for st in range(0, N, 50):
        A = C[st:st + 50]; worse = np.zeros((len(A), N), bool); better = np.zeros((len(A), N), bool)
        amb = np.zeros((len(A), N), bool)
        for j in range(3):
            dlt = C[None, :, j] - A[:, None, j]; worse |= dlt > ETA; better |= dlt < -ETA
            amb |= np.abs(dlt) <= ETA                     # includes exact double ties: tiny true differences exist
        sure = ~worse & better & ~amb                     # dominated with every component decided by more than 1e-9
        for a in range(len(A)):
            i = st + a
            if sure[a].any():
                nd[i] = False; continue
            for j in np.flatnonzero(~worse[a] & amb[a]):  # ambiguous: decide in 50 digits
                if j == i:
                    continue
                close += 1
                fi, fj = Fx(i), Fx(j)
                if all(fj[t] <= fi[t] for t in range(3)) and any(fj[t] < fi[t] for t in range(3)):
                    nd[i] = False; break
    mine = cluster(C[nd]); stored = cluster(np.loadtxt(fpath, delimiter=','))
    d1 = cKDTree(stored).query(mine, p=np.inf)[0].max(); d2 = cKDTree(mine).query(stored, p=np.inf)[0].max()
    same = len(mine) == len(stored) and max(d1, d2) <= TOL
    gpos = int((C[nd] - 0 > 0).all(1).sum())
    print(f'{inst}: formula vs wrapper {ferr:.1e}; {len(classes)} sigma classes (min gap between distinct sigma {mingap:.1e}); '
          f'{N - len(G0)} survivors + {len(G0)} G0 candidates; front {len(mine)} clusters vs stored {len(stored)} clusters; '
          f'identical: {same}; comparisons with a component within 1e-9 decided in 50 digits: {close}')
    if ferr > 1e-12: failures.append(f'{inst}: formula does not reproduce the wrapper')
    if not mingap > 1e3 * ETA: failures.append(f'{inst}: sigma classes not separated')
    if not same: failures.append(f'{inst}: stored front differs')
if failures:
    print('FAIL:', len(failures), 'problem(s)'); [print('  ' + f) for f in failures]; sys.exit(1)
print('PASS: all 3 finite WFG7 instances')
