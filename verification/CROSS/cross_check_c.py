"""Cross-check of the C references (all 35 base problems). Every point of every other pattern of a problem (D, K, DK,
CD, CK, CDK) is admissible in its C instance: same original function and box, T a bijection. Hence no point of the C
reference may be dominated, by more than 1e-9 in every objective, by a point of the other references of the problem.
Reads only catalogue.csv and reference_fronts/. Usage: python3 cross_check_c.py <package root>. Exit 1 on any failure."""
import csv, os, sys, collections
import numpy as np

root = sys.argv[1]; ETA = 1e-9


def dominated_3(Fs, P, eta):
    """mask over Fs: some P_j < Fs_i - eta in every objective (2 or 3 objectives; sweep in f1, Fenwick of min f3 over f2)"""
    if Fs.shape[1] == 2:
        Fs = np.hstack([Fs, np.zeros((len(Fs), 1))]); P = np.hstack([P, np.full((len(P), 1), -1.0)])
    f2 = np.unique(P[:, 1]); pos = np.searchsorted(f2, P[:, 1]) + 1; M = len(f2); fen = np.full(M + 1, np.inf)
    pts = np.argsort(P[:, 0]); ip = 0; out = np.zeros(len(Fs), bool); N = len(P)
    for i in np.argsort(Fs[:, 0]):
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


def dominated_any(Fs, P, eta):
    if Fs.shape[1] <= 3:
        return dominated_3(Fs, P, eta)
    out = np.zeros(len(Fs), bool)
    for s in range(0, len(Fs), 50):
        out[s:s + 50] = (P[None, :, :] <= Fs[s:s + 50, None, :] - eta).all(2).any(1)
    return out


R = list(csv.DictReader(open(os.path.join(root, 'catalogue.csv')))); by = collections.OrderedDict()
for r in R:
    by.setdefault(r['base'], {})[r['pattern']] = r
fails = []
for b, d in by.items():
    if 'C' not in d:
        fails.append(f'{b}: no C instance'); continue
    load = lambda r: np.loadtxt(os.path.join(root, r['reference_front']), delimiter=',', ndmin=2)
    C = load(d['C']); U = np.vstack([load(r) for p, r in d.items() if p != 'C'])
    m = dominated_any(C, U, ETA)
    print(f"{b:8s} C reference ({d['C']['collection_section']}, {len(C)} points): {int(m.sum())} dominated by points of the "
          f"other {len(d) - 1} references ({len(U)} points)")
    if m.any():
        fails.append(f'{b}: {int(m.sum())} dominated points')
if fails:
    print('FAIL:', len(fails), 'problem(s)'); [print('  ' + f) for f in fails]; sys.exit(1)
print(f'PASS: no C reference dominated ({len(by)} problems)')
