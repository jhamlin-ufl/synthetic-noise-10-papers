"""Nat. Commun. 9, 4927 (2018), Fig. 2: Lorentz fits of the spectra after the Origin random numbers are subtracted, and how close the
fitted parameters lie to round numbers. Input: data/figure_inputs/new_papers/nc18_clean.npz (for each of the 40 spectra: row
position t from 0 to 1, published power, power after subtraction, smooth baseline). Writes results/nc2018_peaks.csv."""
import sys, csv
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from common import *
from scipy.optimize import least_squares
from scipy.signal import find_peaks
from scipy.ndimage import median_filter

D = dict(np.load(DATA / 'figure_inputs' / 'new_papers' / 'nc18_clean.npz'))
VEL = [0, 5, 20, 50, 75, 100, 120, 150]; PANEL = 'abcde'; rows = []
for n in sorted(D, key=lambda n: int(n[5:])):
    i = int(n[5:]); t, y, c, b = D[n]; f = .1 + t * 49.9
    if i % 8 < 2: continue                       # 0 and 5 m/s: no emission peaks
    m = median_filter(c - b, 5); pk = find_peaks(m, height=.035, distance=25, width=4)[0]

    def model(q):
        r = q[0] + q[1] * t
        for a, c0, w in q[2:].reshape(-1, 3): r = r + a / (1 + (2 * (f - c0) / w) ** 2)
        return r
    q0 = np.r_[b[0], b[-1] - b[0], np.ravel([(m[j], f[j], .25) for j in pk])]
    r = least_squares(lambda q: model(q) - c, q0, loss='cauchy', f_scale=.003, max_nfev=400)
    e = c - model(r.x)
    print(f'({PANEL[i // 8]}) {VEL[i % 8]:3d} m/s: rows within 0.01 of the fit {(np.abs(e) < .01).mean():.2f}')
    rows += [(PANEL[i // 8], VEL[i % 8], a, c0, abs(w)) for a, c0, w in r.x[2:].reshape(-1, 3)]
with open(RESULTS / 'nc2018_peaks.csv', 'w', newline='') as fh:
    csv.writer(fh).writerows([('panel', 'velocity_m_per_s', 'height', 'center_GHz', 'width_GHz')] + [(p, v, f'{a:.4f}', f'{c0:.4f}', f'{w:.4f}') for p, v, a, c0, w in rows])
P = np.array([q[2:] for q in rows if q[2] > .045 and q[4] > .1])
print('peaks listed in the report:', len(P))
K = [q for q in rows if q[2] > .045 and q[4] > .1]
top = {(p_, v): max(q[2] for q in K if q[:2] == (p_, v)) for p_, v, *_ in K}
h = np.array([q[2] for q in K if q[2] < top[q[:2]]])            # the weaker peaks: all but the strongest of each spectrum
d = np.abs(h / .05 - np.round(h / .05)) * .05
print('weaker peaks with heights within 0.005 of a multiple of 0.05:', int((d < .005).sum()), 'of', len(h), '(expected by chance: about %.0f)' % (len(h) * .2))
d = np.abs(P[:, 1] * 2 - np.round(P[:, 1] * 2)) / 2
print('centers within 0.002 GHz of a multiple of 0.5 GHz:', int((d < .002).sum()), 'of', len(P))
print('widths, rounded to 0.1 GHz, largest deviation: %.4f GHz' % np.abs(P[:, 2] - P[:, 2].round(1)).max())
