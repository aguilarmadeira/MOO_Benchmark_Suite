"""Regression checks of the NUMERICAL WFG8 references CD, CK, CDK (complementary section). Not a certificate.
Does not import the generator. Inputs: stored fronts and the node values decoded by the public wrapper
(wfg8_finite_export.m run on these instances; only the finite coordinates are used).
Usage: python3 wfg8_check_mixed.py <module dir> <export dir>
(a) G: for each stored point, (x, G) is recovered from F (S^-1 (F - G (1,1,1)) on the unit sphere); 20 000 random
    admissible distance vectors at its position sum must not give g < G - 1e-9 (reserved random seed 9000000);
(b) no stored point is dominated by any of 20 000 Halton decision vectors of the instance (reserved index range);
(c) the stored points are mutually nondominated.
Exit 1 if (a), (b) or (c) fails."""
import sys, os, csv
import numpy as np
root, ex = sys.argv[1], sys.argv[2]; SV = np.array([2.0, 4.0, 6.0]); w = 1 / SV
e_np = lambda u: np.where(u <= 0.5, 0.02 + 1.96 * u, 98.0 * u - 48.0)
sl_np = lambda t: np.abs(t - 0.35) / np.where(t < 0.35, 0.35, 0.65)
def gfun(sig, Yd):
    acc = np.full(len(Yd), sig, float) if np.isscalar(sig) else sig.copy(); g = np.zeros(len(Yd))
    for j in range(4):
        u = acc / (4 + j); t = np.where(Yd[:, j] > 0, np.abs(Yd[:, j]) ** e_np(u), 0.0) if (Yd[:, j] > 0).all() else np.where(Yd[:, j] > 0, np.where(Yd[:, j] > 0, Yd[:, j], 1.0) ** e_np(u), 0.0); g += sl_np(t); acc = acc + Yd[:, j]
    return g / 4
def halton(i, b):
    f, r = 1.0, 0.0
    while i > 0:
        f /= b; r += f * (i % b); i //= b
    return r
cat = {r['instance']: r for r in csv.DictReader(open(os.path.join(root, 'catalogue.csv')))}
fails = []; rng = np.random.default_rng(9000000)
for inst in ['wfg8_cd_8D', 'wfg8_ck_8D', 'wfg8_cdk_8D']:
    F = np.loadtxt(os.path.join(root, 'reference_fronts', inst + '_front.csv'), delimiter=','); types = cat[inst]['types']
    Yn = np.loadtxt(os.path.join(ex, inst + '_nodes.csv'), delimiter=','); m = Yn.shape[1]
    # recover G: |S^-1 F - G w| = 1 -> quadratic in G, smaller non-negative root
    a = (w * w).sum(); bq = -2 * ((F / SV) * w).sum(1); c = ((F / SV) ** 2).sum(1) - 1
    G = (-bq - np.sqrt(np.maximum(bq * bq - 4 * a * c, 0))) / (2 * a)
    H = (F - G[:, None]) / SV; x1 = 2 / np.pi * np.arccos(np.clip(H[:, 2], -1, 1))
    x2 = np.where(x1 > 1e-9, 2 / np.pi * np.arctan2(H[:, 0], H[:, 1]), 0.0)
    sig = 2 * (x1 + x2); improve = 0
    sel = np.unique(np.round(sig, 9), return_index=True)[1]
    for i in sel:
        Yd = rng.random((20000, 4))
        for j in range(4):
            if types[4 + j] != 'C':
                Yd[:, j] = Yn[4 + j, rng.integers(0, m, 20000)]
        if gfun(sig[i], Yd).min() < G[i] - 1e-9:
            improve += 1
    Hd = np.array([[halton(9000000 + i, p) for p in (2, 3, 5, 7, 11, 13, 17, 19)] for i in range(1, 20001)])
    Y = Hd.copy()
    for j in range(8):
        if types[j] != 'C':
            Y[:, j] = Yn[j, np.minimum((Hd[:, j] * m).astype(int), m - 1)]
    gH = gfun(Y[:, :4].sum(1), Y[:, 4:]); aa, bb = np.pi * (Y[:, 0] + Y[:, 1]) / 4, np.pi * (Y[:, 2] + Y[:, 3]) / 4
    FH = gH[:, None] + SV * np.stack([np.sin(aa) * np.sin(bb), np.sin(aa) * np.cos(bb), np.cos(aa)], -1); dom = 0
    for s in range(0, len(F), 500):
        A = F[s:s + 500]; D = FH[None, :, :] - A[:, None, :]; dom += int(((D <= 0).all(2) & (D < 0).any(2)).any(1).sum())
    dself = 0
    for s in range(0, len(F), 200):
        A = F[s:s + 200]; D = F[None, :, :] - A[:, None, :]; dself += int(((D <= 0).all(2) & (D < 0).any(2)).any(1).sum())
    print(f'{inst}: {len(F)} stored points, G in [{G.min():.4g}, {G.max():.4g}]; {len(sel)} position sums: random search improves G at {improve}; '
          f'dominated by reserved Halton decision vectors: {dom}; dominated by another stored point: {dself}')
    if improve or dom or dself: fails.append(inst)
if fails:
    print('FAIL:', fails); sys.exit(1)
print('PASS (regression only): 3 numerical WFG8 references')
