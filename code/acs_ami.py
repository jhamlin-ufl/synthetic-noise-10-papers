"""ACS Appl. Mater. Interfaces 11, 17654 (2019), Fig. 2 (read from arXiv:1902.03758; the journal version has the same curves): noise shared by two samples, and Origin random numbers in their difference.

Reads data/papers/2019_ACSAMI_11_17654/*.csv and writes results/acs2019.csv and data/affected_acs_ami_2019.csv.
"""
import csv
from pathlib import Path
import numpy as np
from scipy.signal import fftconvolve
from origin_random import uniform

ROOT = Path(__file__).resolve().parent.parent
FOLDER = ROOT / 'data' / 'papers' / '2019_ACSAMI_11_17654'
FIELDS = ['2.00', '1.85', '1.60', '1.40', '1.15', '0.90', '0.65', '0.40']      # kOe, top to bottom
FIRST = [None, 885, 1287, 1689, 2091, 2493, 2895, 3297]
UNIT = 29.22                                    # points per unit of the vertical axis, from the tick labels
K = np.array([2, -3, -6, 14, -6, -3, 2]) / 21   # value minus local quadratic fit over 7 points
U = uniform(60000)


def res(v):
    return np.convolve(v, K, 'valid')


def curve(sample, field):
    """Frequency (GHz) and signal (units of the figure, median set to zero) of one curve."""
    p = np.loadtxt(FOLDER / ('fig2_%s_%s_kOe.csv' % (sample, field)), delimiter=',', skiprows=1)
    return 4 + (p[:, 0] - p[0, 0]) / (92 / 16), (p[:, 1] - np.median(p[:, 1])) / UNIT


def quiet(a, b):
    """Points at least 10 steps away from the signal in both curves."""
    return ~(np.convolve((np.abs(a) > 0.137) | (np.abs(b) > 0.137), np.ones(21), 'same') > 0)[3:-3]


def best_position(d):
    """Position with the largest correlation of residuals, over the numbers in U."""
    u, q = res(U), res(d); s = 1.4826 * np.median(np.abs(q)); q = np.clip(q, -3.5 * s, 3.5 * s); q = q - q.mean(); n = len(q)
    c, c2 = np.cumsum(np.r_[0, u]), np.cumsum(np.r_[0, u * u])
    r = fftconvolve(u, q[::-1], 'valid') / np.sqrt((c2[n:] - c2[:-n] - (c[n:] - c[:-n])**2 / n) * (q @ q)); return int(np.abs(r).argmax()) + 1


if __name__ == '__main__':
    r = lambda a, b: np.corrcoef(a, b)[0, 1]
    out, aff = [], []
    for f, p in zip(FIELDS, FIRST):
        (_, a), (_, b) = curve('plain', f), curve('groove35nm', f); w = quiet(a, b); A, B = res(a)[w], res(b)[w]
        row = [f, int(w.sum()), '%.4f' % r(A, B), '%.2f' % max(abs(r(A, np.roll(res(b), j)[w])) for j in range(5, 300))]
        if p:
            assert best_position(a - b) == p, (f, p); u = U[p - 1:p - 1 + len(a)]; g = res(u)[w]; s = np.polyfit(g, res(a - b)[w], 1)[0]
            row += [p, '%.4f' % r(g, A - B), '%.3f' % s, '%.2f' % r(g, A), '%.2f' % r(g, B), '%.4f' % r(A - s * g, B)]; aff.append(['Fig. 2, left', f + ' kOe, plain sample', '%d-%d' % (p, p + len(a) - 1)])
        else: row += [''] * 6
        out.append(row); print(row)
    for name, head, rows in (('results/acs2019.csv', ['field_kOe', 'points_without_signal', 'noise_correlation_between_samples', 'largest_at_other_shifts', 'first_position', 'correlation_difference_with_origin', 'scale', 'plain_with_origin', 'groove_with_origin', 'noise_correlation_after_removal'], out),
                             ('data/affected_acs_ami_2019.csv', ['figure', 'curve', 'origin_numbers'], aff)):
        with open(ROOT / name, 'w', newline='') as h: csv.writer(h).writerows([head] + rows)
