"""Nat. Nanotechnol. 20, 1764 (2025): deposited data compared with Origin random numbers and with formulas.

Writes results/nnano2025_voltage.csv, results/nnano2025_microwave.csv and data/affected_nat_nanotechnol_2025.csv.
"""
import csv, re
from pathlib import Path
import numpy as np
from scipy.signal import fftconvolve
from origin_random import uniform

ROOT = Path(__file__).resolve().parent.parent
DEP = ROOT / 'data' / 'deposited' / '7hy5n477tj_v1'
FIELDS = [round(1.73 + 0.02 * i, 2) for i in range(12)]
FIRST = {'a': [627224, 627791, 628358, 628925, 629492, 634028, 633461, 632894, 632327, 631760, 631193, 630626],
         'b': [634622, 635189, 635756, 636323, 637457, 638024, 638591, 639158, 639725, 640292, 640859, 641426]}
# bare strip: n, A, I0 (uA), w (uA) for each field
PAR = [(44.5, 8.3, 42.4, 1.00), (46.0, 6.5, 42.2, 0.95), (47.4, 5.2, 42.0, 0.90), (49.0, 4.0, 41.8, 0.85), (50.5, 2.5, 41.6, 0.80), (51.4, 1.5, 41.4, 0.75),
       (52.3, 1.3, 41.2, 0.70), (53.2, 1.0, 41.0, 0.65), (53.9, 1.0, 40.8, 0.60), (54.8, 1.5, 40.6, 0.55), (55.6, 1.9, 40.4, 0.50), (56.4, 1.0, 40.2, 0.45)]
# microwave, second scans: field -> peak height, center (GHz), first position
MW = {1.874: (0.77, 40.835, 41915), 1.8788: (0.76, 41.035, 74959), 1.8836: (0.74, 41.237, 76461), 1.8884: (0.70, 41.440, 77963), 1.8932: (0.60, 41.660, 79465), 1.898: (0.50, 41.880, 43417)}
U = uniform(660000)
K = np.array([2, -3, -6, 14, -6, -3, 2]) / 21     # value minus local quadratic fit over 7 points


def table(start):
    """Rows of a deposited text file: first column, then one column per field (mV or kOhm)."""
    f = next(DEP.glob(start + '*')); rows = []
    for l in f.read_text(encoding='latin-1').splitlines()[2:]:
        m = re.match(r'\s*([\d.]+)\s*(.*)', l)
        if m:
            v = [c.strip() for c in re.split(r'\t', m[2])] if '\t' in m[2] else m[2].split()
            rows.append([float(m[1])] + [float(c) if re.match(r'^-?[\d.]', c) else np.nan for c in (v + [''] * 12)[:12]])
    return np.array(rows)


def scale(I):
    """Factor (mV) that multiplies the random numbers: polynomial fitted once to both samples."""
    return 3.35783907e-02 - 1.87755940e-03 * I + 5.04436969e-05 * I**2 - 4.02237827e-07 * I**3


def formula(i, I):
    n, A, c, w = PAR[i]
    return 1.27 * (n + A / (1 + np.exp(-(I - c) / w))) * I / 1000


def voltage(panel, i):
    """I (uA), V (mV) and the random numbers of one curve, up to the point before the last one ahead of the jump."""
    t = table('fig2' + panel); V = t[:, i + 1]; ok = np.isfinite(V); I, V = t[ok, 0], V[ok]
    jump = np.flatnonzero(np.diff(V) > 0.1); n = jump[0] if len(jump) else len(V) - 1
    p = FIRST[panel][i]
    return I[:n], V[:n], U[p - 1:p - 1 + n]


def column(panel, i):
    """I (uA) and V (mV) of one curve as plotted in the report, up to and including the last point before the jump."""
    t = table('fig2' + panel); V = t[:, i + 1]; ok = np.isfinite(V); I, V = t[ok, 0], V[ok]
    jump = np.flatnonzero(np.diff(V) > 0.1); n = jump[0] + 1 if len(jump) else len(V)
    return I[:n], V[:n]


def microwave():
    """Second scans of the file for Fig. 3(b): field -> f (GHz), signal."""
    L = [l.split('\t') for l in next(DEP.glob('fig3b*')).read_text(encoding='latin-1').splitlines()[1:]]
    a = np.array([[float(v) for v in l[:3]] for l in L if len(l) >= 3 and re.match(r'^-?[\d.]', l[2].strip())])
    return {h: a[np.abs(a[:, 0] - h) < 1e-6][-1200:, 1:] for h in MW}


def mw_formula(h, f):
    A, c, _ = MW[h]
    return A / (1 + ((f - c) / 0.08)**2) + 0.025 * np.sin(5 * f) + 0.010 * np.sin(10 * f) + 0.005 * np.sin(20 * f) - 0.025


def best_position(v):
    """Position with the largest correlation of residuals among the numbers in U, and that correlation."""
    u, q = np.convolve(U, K, 'valid'), np.convolve(v, K, 'valid'); q = q - q.mean(); n = len(q)
    s, s2 = np.cumsum(np.r_[0, u]), np.cumsum(np.r_[0, u * u])
    r = fftconvolve(u, q[::-1], 'valid') / np.sqrt((s2[n:] - s2[:-n] - (s[n:] - s[:-n])**2 / n) * (q @ q)); i = np.abs(r).argmax()
    return int(i) + 1, r[i]


if __name__ == '__main__':
    out, aff, every = [], [], []
    for panel in 'ab':
        for i, B in enumerate(FIELDS):
            I, V, u = voltage(panel, i); pos, r = best_position(V); clean = V - scale(I) * (u - 0.5)
            assert pos == FIRST[panel][i], (panel, B, pos)
            rms = ''
            if panel == 'a':
                d = 1000 * (clean - formula(i, I)); every += list(d); rms = '%.4f' % np.sqrt((d**2).mean())
            out.append(['2(%s)' % panel, '%.2f' % B, len(V), pos, '%.4f' % r, rms]); aff.append(['Fig. 2(%s)' % panel, '%.2f T' % B, 'fig2' + panel, '%d-%d' % (pos, pos + len(V) - 1)])
    R = table('fig2c'); m = R[:, 0] < 36.05; i = FIELDS.index(1.85)
    print('spreadsheet test, Fig. 2(c), 1.85 T, first %d resistances: correlation %.4f' % (m.sum(), np.corrcoef(R[m, i + 1], U[FIRST['a'][i] - 1:][:m.sum()])[0, 1]))
    print('bare strip: %d voltages, rms difference from formula plus random numbers %.4f uV, largest %.3f uV' % (len(every), np.sqrt(np.mean(np.square(every))), np.abs(every).max()))
    mw = []
    for h, s in microwave().items():
        p = MW[h][2]; d = s[:, 1] - mw_formula(h, s[:, 0]) - 0.07 * U[p - 1:p - 1 + len(s)]
        mw.append([h, len(s), MW[h][0], '%.3f' % MW[h][1], p, '%.1e' % np.sqrt((d**2).mean()), '%.1e' % np.abs(d).max()]); aff.append(['deposited data for Fig. 3(b)', '%g T, second scan' % h, 'fig3b', '%d-%d' % (p, p + len(s) - 1)])
    aff.append(['deposited data for Fig. 3(b)', '1.8692 T, second scan', 'fig3b', '74332-74656'])
    for name, head, rows in (('results/nnano2025_voltage.csv', ['figure', 'field_T', 'points', 'first_position', 'correlation', 'misfit_formula_uV'], out),
                             ('results/nnano2025_microwave.csv', ['field_T', 'points', 'height', 'center_GHz', 'first_position', 'rms_difference', 'largest_difference'], mw),
                             ('data/affected_nat_nanotechnol_2025.csv', ['figure', 'curve', 'file', 'origin_numbers'], aff)):
        with open(ROOT / name, 'w', newline='') as f: csv.writer(f).writerows([head] + rows)
    print('microwave: largest difference', max(float(r[-1]) for r in mw))
