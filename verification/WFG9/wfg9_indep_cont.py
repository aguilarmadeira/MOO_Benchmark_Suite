"""Independent check of the WFG9 C reference (does not import the generator or wfg_ampl.py): every stored vector on the
scaled sphere and on the grid j/171; 2000 Halton targets realised independently with a construction different from the
generator's (distances: d* right to left; positions backwards with the right narrow branch t = 0.35 + 0.001 a and
p2 = p4 = 0), evaluated with WFG9 written again from WFG9.mod: g = 0 and S h(x) within 1e-11 (the double evaluation of
WFG9 has errors up to ~3e-12, docs/REFERENCE_FRONTS.md); regression: no stored point dominated by 20 000 Halton decision vectors.
Exit 1 on any failure.  Usage: python3 wfg9_indep_cont.py <module dir>"""
import sys, os
import numpy as np
root = sys.argv[1]; SV = np.array([2.0, 4.0, 6.0])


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



def halton(i, b):
    f, r = 1.0, 0.0
    while i > 0:
        f /= b; r += f * (i % b); i //= b
    return r


fails = []
path = os.path.join(root, 'reference_fronts', 'wfg9_c_8D_front.csv')
if not os.path.exists(path):
    print('wfg9_c_8D: missing'); sys.exit(1)
F = np.loadtxt(path, delimiter=',')
r = np.sqrt(((F / SV) ** 2).sum(1)); x1 = 2 / np.pi * np.arccos(np.clip(F[:, 2] / 6, -1, 1))
x2 = np.where(x1 > 1e-9, 2 / np.pi * np.arctan2(F[:, 0] / 2, F[:, 1] / 4), 0.0)
ok = (np.abs(r - 1) <= 1e-12) & (np.abs(x1 * 171 - np.round(x1 * 171)) <= 1e-7) & ((x1 <= 1e-9) | (np.abs(x2 * 171 - np.round(x2 * 171)) <= 1e-7))
yd = np.zeros(4); yd[3] = 0.35
for j in (2, 1, 0):
    yd[j] = 0.35 ** (1 / float(expo(np.array(yd[j + 1:].mean()))))
sig = yd.sum(); worst = 0.0; gmax = 0.0
for k in range(1, 2001):
    a1, a2 = halton(k, 2), halton(k, 3)
    tt = [0.35 + 0.001 * a1, 0.35, 0.35 + 0.001 * a2, 0.35]; y = np.zeros(8); y[4:] = yd
    for i in (3, 2, 1, 0):
        y[i] = tt[i] ** (1 / float(expo(np.array((y[i + 1:4].sum() + sig) / (7 - i)))))
    f = F_full(y[None, :])[0]; g = gdist(yd[None, :])[0]; a, b = np.pi * a1 / 2, np.pi * a2 / 2
    worst = max(worst, np.abs(f - SV * np.array([np.sin(a) * np.sin(b), np.sin(a) * np.cos(b), np.cos(a)])).max()); gmax = max(gmax, abs(g))
H = np.array([[halton(i, p) for p in (2, 3, 5, 7, 11, 13, 17, 19)] for i in range(1, 20001)]); FH = F_full(H); dom = 0
for s in range(0, len(F), 500):
    A = F[s:s + 500]; D = FH[None, :, :] - A[:, None, :]; dom += int(((D <= 0).all(2) & (D < 0).any(2)).any(1).sum())
print(f'wfg9_c_8D: {len(F)} stored points; on the sphere and on the grid: {int(ok.sum())}; d* = {np.round(yd, 6).tolist()}, g(d*) = {gmax:.1e}; '
      f'independent realisation of 2000 targets: max error {worst:.1e}; dominated by Halton: {dom}')
if ok.sum() != len(F): fails.append('points off the specification')
if worst > 1e-11 or gmax > 1e-15: fails.append('realisation error')
if dom: fails.append('dominated points')
if fails:
    print('FAIL:', fails); sys.exit(1)
print('PASS: wfg9_c_8D')
