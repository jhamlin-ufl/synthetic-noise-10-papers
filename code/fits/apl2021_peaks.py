"""Appl. Phys. Lett. 118, 022408 (2021), Fig. 2: after the derivative of the Origin random numbers is subtracted, each spectrum is fitted
by a straight line plus derivatives of Lorentz curves, added one at a time where the remaining signal is largest. Input:
data/figure_inputs/new_papers/p71_<n>.npz (points of curve n read from the figure, page units, with the positions of their numbers).
Writes results/apl2021_peaks.csv; the fits used for the figures are in data/figure_inputs/new_papers/p71fit_<n>.npz."""
import sys, csv
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from common import *
from scipy.optimize import least_squares

ms = lambda v: 1.4826 * np.median(np.abs(v))
Y0 = {0: -246.65, 1: -196.42, 2: -146.19, 3: -95.96, 4: -246.65, 5: -196.42, 6: -146.19, 7: -95.96}   # page position of zero
NAME = {0: 'D = 15', 1: 'D = 10', 2: 'D = 5', 3: 'D = 0', 4: 'tau = 50 ms', 5: 'tau = 10 ms', 6: 'tau = 2 ms', 7: 'tau = 0'}
L = lambda H, c, w: 1 / (1 + (2 * (H - c) / w) ** 2)
dL = lambda H, c, w: -8 * (H - c) / w ** 2 * L(H, c, w) ** 2 * w
out = []
for c in (0, 1, 2, 7, 4, 5, 6):
    d = np.load(DATA / 'figure_inputs' / 'new_papers' / f'p71_{c}.npz'); H0 = 8.5 if c < 4 else 13.5
    H = H0 + .002 * (d['pos'] - d['pos'][0])
    q = d['q'] if 'q' in d else d['y'] - d['a'] * DERIV[d['pos']]
    q = (q - Y0[c]) / 19.34
    dx = lambda p: p[0] + p[1] * (H - H0) + sum(p[2 + 3 * k] * dL(H, p[3 + 3 * k], p[4 + 3 * k]) for k in range((len(p) - 2) // 3))
    p = np.r_[0., 0.]; W0 = .22; ker = dL(np.arange(-.4, .4001, .002), 0, W0)
    for n in range(12):
        ct = np.arange(H[0], H[-1], .002); g = np.interp(ct, H, q - dx(p))
        cc = np.convolve(g, ker[::-1], 'same') / np.dot(ker, ker)
        for k in range(n): cc[np.abs(ct - p[3 + 3 * k]) < .15] = 0
        j = int(cc.argmax())
        if cc[j] < .008: break
        p = least_squares(lambda v: (dx(v) - q) / .003, np.r_[p, cc[j], ct[j], W0], loss='soft_l1', max_nfev=60).x
    z = q - dx(p); o = np.argsort(-p[3::3]); A = p[2::3] * p[4::3]
    ref = np.load(DATA / 'figure_inputs' / 'new_papers' / f'p71fit_{c}.npz')['p']
    print(f'{NAME[c]:12s} peaks {(len(p) - 2) // 3}, points within 0.01 of the fit {(np.abs(z) < .01).mean():.3f}, '
          f'largest difference from the stored fit {np.abs(p - ref).max() if len(p) == len(ref) else float("nan"):.1e}')
    print('   heights relative to the largest:', ' '.join('%.3f' % v for v in (A[o] / A[o][0])[:8]))
    out += [(NAME[c], f'{p[3 + 3 * k]:.4f}', f'{p[4 + 3 * k]:.4f}', f'{A[k] / A[o][0]:.4f}') for k in o]
with open(RESULTS / 'apl2021_peaks.csv', 'w', newline='') as fh:
    csv.writer(fh).writerows([('curve', 'field_kOe', 'width_kOe', 'height_relative')] + out)
