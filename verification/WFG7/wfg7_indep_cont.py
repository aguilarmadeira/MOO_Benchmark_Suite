"""Independent check of the WFG7 continuous / mixed references (C, CD, CK, CDK). Does not import the generator or
wfg_ampl.py: WFG7 is written again from WFG7.mod (b_param on the positions with u_i = mean of y_{i+1..8}, s_linear on the
distances, r_sum, concave h, S = (2, 4, 6)). Usage: python3 wfg7_indep_cont.py <module dir>

(a) every stored vector lies on the scaled sphere (g = 0) and its (x1, x2), recovered from f, lies on the sample grid
    j/171 (within 1e-9) — the file is the specified sample of the whole octant;
(b) realisability, independently of the generator: for 2000 Halton targets (x1, x2) in [0,1]^2 and each pattern, positions
    are constructed here (backwards, finite nodes 0 / 1) and the full 8-variable formula must return g = 0 and
    S h(x target) within 1e-12;
(c) regression: no stored point is dominated by any of 20 000 Halton decision vectors of the instance.
All four instances are required; any failure exits with code 1."""
import sys, os, csv
import numpy as np

root = sys.argv[1]; S = np.array([2.0, 4.0, 6.0]); A_, B_, C_ = 0.98 / 49.98, 0.02, 50.0


def ex(u):
    return B_ + (C_ - B_) * (A_ - (1 - 2 * u) * np.abs(np.floor(0.5 - u) + A_))


def wfg7(Y):
    """Y: (n, 8) normalised y; returns F (n, 3)"""
    T = np.empty((len(Y), 4))
    for i in range(4):
        u = Y[:, i + 1:].mean(1); T[:, i] = np.where(Y[:, i] > 0, Y[:, i] ** ex(u), 0.0)
    d = np.abs(Y[:, 4:] - 0.35) / np.abs(np.floor(0.35 - Y[:, 4:]) + 0.35)
    g = d.mean(1); x1 = (T[:, 0] + T[:, 1]) / 2; x2 = (T[:, 2] + T[:, 3]) / 2
    a, b = np.pi * x1 / 2, np.pi * x2 / 2
    return g[:, None] + S * np.stack([np.sin(a) * np.sin(b), np.sin(a) * np.cos(b), np.cos(a)], -1)


def construct(types, x1, x2):
    y = np.full(8, 0.35)
    for (a, b), xv in [((2, 3), x2), ((0, 1), x1)]:
        e = lambda i: ex(y[i + 1:].mean())
        if types[a] == 'C' and types[b] == 'C':
            y[b] = xv ** (1 / e(b)); y[a] = xv ** (1 / e(a))
        else:
            fi, ci = (b, a) if types[a] == 'C' else (a, b)
            v = 0.0 if xv <= 0.5 else 1.0; y[fi] = v
            y[ci] = (2 * xv - v) ** (1 / e(ci))
    return y


def halton(i, b):
    f, r = 1.0, 0.0
    while i > 0:
        f /= b; r += f * (i % b); i //= b
    return r


cat = {r['instance']: r for r in csv.DictReader(open(os.path.join(root, 'catalogue.csv')))}
failures = []
for inst in ['wfg7_c_8D', 'wfg7_cd_8D', 'wfg7_ck_8D', 'wfg7_cdk_8D']:
    path = os.path.join(root, 'reference_fronts', inst + '_front.csv')
    if inst not in cat or not os.path.exists(path):
        failures.append(f'{inst}: missing'); print(failures[-1]); continue
    types, m = cat[inst]['types'], int(cat[inst]['m'] or 0)
    F = np.loadtxt(path, delimiter=',', ndmin=2)
    r = np.sqrt(((F / S) ** 2).sum(1))
    x1 = 2 / np.pi * np.arccos(np.clip(F[:, 2] / 6, -1, 1))
    x2 = np.where(x1 > 1e-9, 2 / np.pi * np.arctan2(F[:, 0] / 2, F[:, 1] / 4), 0.0)
    on_grid = (np.abs(x1 * 171 - np.round(x1 * 171)) <= 1e-9 * 171) & ((x1 <= 1e-9) | (np.abs(x2 * 171 - np.round(x2 * 171)) <= 1e-9 * 171))
    ok_a = (np.abs(r - 1) <= 1e-12) & on_grid
    H = np.array([[halton(i, 2), halton(i, 3)] for i in range(1, 2001)])
    worst = 0.0
    for t1, t2 in H:
        y = construct(types, t1, t2)
        if not all((0 <= v <= 1) for v in y):
            worst = np.inf; break
        f = wfg7(y[None, :])[0]; a, b = np.pi * t1 / 2, np.pi * t2 / 2
        worst = max(worst, np.abs(f - S * np.array([np.sin(a) * np.sin(b), np.sin(a) * np.cos(b), np.cos(a)])).max())
    HD = np.array([[halton(i, p) for p in (2, 3, 5, 7, 11, 13, 17, 19)] for i in range(1, 20001)])
    fin = np.array([t != 'C' for t in types]); grid = np.floor(HD * m) / (m - 1) if m > 1 else HD
    Y = np.where(fin, grid, HD)
    # finite distance nodes are not canonical (knot at 0.35); for the regression any point of [0,1]^8 is admissible for C
    FH = wfg7(np.clip(Y, 0, 1)); dom = 0
    for s in range(0, len(F), 500):
        A = F[s:s + 500]; D = FH[None, :, :] - A[:, None, :]
        dom += int(((D <= 0).all(2) & (D < 0).any(2)).any(1).sum())
    print(f'{inst}: {len(F)} stored points; on the scaled sphere and on the grid j/171: {int(ok_a.sum())} (max |r - 1| {np.abs(r - 1).max():.1e}); '
          f'independent realisation of 2000 targets at g = 0: max error {worst:.1e}; dominated by a Halton decision vector: {dom}')
    if ok_a.sum() != len(F): failures.append(f'{inst}: {len(F) - int(ok_a.sum())} points off the specification')
    if not worst <= 1e-12: failures.append(f'{inst}: realisation error {worst:.1e}')
    if dom: failures.append(f'{inst}: {dom} points dominated')
if failures:
    print('FAIL:', len(failures), 'problem(s)'); [print('  ' + f) for f in failures]; sys.exit(1)
print('PASS: all 4 continuous / mixed WFG7 instances')
