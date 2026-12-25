"""Independent check of the WFG8 C reference (does not import the generator): every stored vector on the scaled sphere and
on the grid j/171; 2000 Halton targets realised independently (positions y1 = y2 = x1, y3 = y4 = x2; distances
y_i = 0.35^(1/e(u_i)), left to right) must give g = 0 and S h(x) (<= 1e-12) with the formula written again from WFG8.mod;
regression: no stored point dominated by 20 000 Halton decision vectors. Exit 1 on any failure.
Usage: python3 wfg8_indep_cont.py <module dir>"""
import sys, os
import numpy as np
root = sys.argv[1]; SV = np.array([2.0, 4.0, 6.0])
e_np = lambda u: np.where(u <= 0.5, 0.02 + 1.96 * u, 98.0 * u - 48.0)
sl_np = lambda t: np.abs(t - 0.35) / np.where(t < 0.35, 0.35, 0.65)
def F_full(Y):
    acc = Y[:, :4].sum(1); g = np.zeros(len(Y))
    for j in range(4, 8):
        u = acc / j; t = np.where(Y[:, j] > 0, Y[:, j] ** e_np(u), 0.0); g += sl_np(t); acc = acc + Y[:, j]
    g /= 4; a, b = np.pi * (Y[:, 0] + Y[:, 1]) / 4, np.pi * (Y[:, 2] + Y[:, 3]) / 4
    return g[:, None] + SV * np.stack([np.sin(a) * np.sin(b), np.sin(a) * np.cos(b), np.cos(a)], -1), g
def halton(i, b):
    f, r = 1.0, 0.0
    while i > 0:
        f /= b; r += f * (i % b); i //= b
    return r
fails = []
path = os.path.join(root, 'reference_fronts', 'wfg8_c_8D_front.csv')
if not os.path.exists(path):
    print('wfg8_c_8D: missing'); sys.exit(1)
F = np.loadtxt(path, delimiter=',')
r = np.sqrt(((F / SV) ** 2).sum(1)); x1 = 2 / np.pi * np.arccos(np.clip(F[:, 2] / 6, -1, 1))
x2 = np.where(x1 > 1e-9, 2 / np.pi * np.arctan2(F[:, 0] / 2, F[:, 1] / 4), 0.0)
ok = (np.abs(r - 1) <= 1e-12) & (np.abs(x1 * 171 - np.round(x1 * 171)) <= 1e-7) & ((x1 <= 1e-9) | (np.abs(x2 * 171 - np.round(x2 * 171)) <= 1e-7))
worst = 0.0
for k in range(1, 2001):
    t1, t2 = halton(k, 2), halton(k, 3); y = np.zeros(8); y[:4] = [t1, t1, t2, t2]; acc = y[:4].sum()
    for j in range(4, 8):
        y[j] = 0.35 ** (1 / float(e_np(np.array(acc / j)))); acc += y[j]
    f, g = F_full(y[None, :]); a, b = np.pi * t1 / 2, np.pi * t2 / 2
    worst = max(worst, abs(g[0]), np.abs(f[0] - SV * np.array([np.sin(a) * np.sin(b), np.sin(a) * np.cos(b), np.cos(a)])).max())
H = np.array([[halton(i, p) for p in (2, 3, 5, 7, 11, 13, 17, 19)] for i in range(1, 20001)]); FH, _ = F_full(H); dom = 0
for s in range(0, len(F), 500):
    A = F[s:s + 500]; D = FH[None, :, :] - A[:, None, :]; dom += int(((D <= 0).all(2) & (D < 0).any(2)).any(1).sum())
print(f'wfg8_c_8D: {len(F)} stored points; on the sphere and on the grid: {int(ok.sum())}; independent realisation of 2000 targets: max error {worst:.1e}; dominated by Halton: {dom}')
if ok.sum() != len(F): fails.append('points off the specification')
if worst > 1e-12: fails.append('realisation error')
if dom: fails.append('dominated points')
if fails:
    print('FAIL:', fails); sys.exit(1)
print('PASS: wfg8_c_8D')
