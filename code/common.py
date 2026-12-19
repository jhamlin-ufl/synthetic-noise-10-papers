"""Shared helpers: Origin's random numbers, the curves read from the figures, residuals, and plot style.

Conventions
  U[0] is the first number Origin's uniform() returns after a fresh start (position 1).
  Curves are in page coordinates of the figure file (points, 1/72 inch), y upward.
"""
import csv, re
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, ConnectionPatch
from scipy.signal import savgol_filter, fftconvolve

ROOT = Path(__file__).resolve().parent.parent
DATA, RESULTS = ROOT / 'data', ROOT / 'results'
FIG = RESULTS / 'figures'                   # recomputed figures; the report itself uses the files in report/figures
FW = 6.5                                    # text width of the report, inches
plt.rcParams.update({'font.size': 9.5, 'axes.labelsize': 9.5, 'axes.titlesize': 9.5, 'xtick.labelsize': 8.5,
                     'ytick.labelsize': 8.5, 'legend.fontsize': 8.5, 'figure.dpi': 150, 'savefig.bbox': 'tight',
                     'pdf.fonttype': 42, 'axes.spines.top': False, 'axes.spines.right': False, 'lines.linewidth': 1.0,
                     'axes.prop_cycle': matplotlib.cycler(color=['#0077BB', '#EE7733', '#009988', '#CC3311', '#33BBEE', '#EE3377', '#BBBBBB'])})

from origin_random import uniform
U = uniform(1_100_000)                      # calculated; origin_random.py checks the first 60,000 against the numbers saved from Origin
DERIV = np.r_[0, U[2:] - U[:-2], 0]         # DERIV[i] = U[i+1] - U[i-1]: the derivative of the sequence (APL 2021)


def lres(v):
    """Residual: data minus a smooth fit (Savitzky-Golay, 7 points, 2nd order)."""
    return v - savgol_filter(v, 7, 2)


SMOOTH = savgol_filter(U, 5, 2)             # random numbers smoothed over five points
RU, RSMOOTH = lres(U), lres(SMOOTH)


def read_points(file):
    """x, y of one file below data/papers."""
    p = np.loadtxt(DATA / 'papers' / file, delimiter=',', skiprows=1, ndmin=2)
    return p[:, 0], p[:, 1]


def white(v):
    """Residual divided by its local scatter (median over 101 points) and limited to 4: for spectra whose noise size changes (Nat Commun 2018)."""
    from scipy.ndimage import median_filter
    e = lres(v)[3:-3]
    s = np.maximum(1.4826 * median_filter(np.abs(e), 101, mode='nearest'), 1e-3)
    return np.clip(e / s, -4, 4)


class Curve:
    """One row of data/affected_curves.csv with its points.
    Rows whose file is below data/points/ give, for every point, the position of its Origin number (columns position, position_2, ...);
    there the column numbers says whether the numbers themselves or their derivative are used."""
    def __init__(self, q):
        self.id, self.paper, self.panel, self.label = q['id'], q['paper'], q['panel'], q['curve']
        self.numbers, self.method = q.get('numbers') or 'every number', q.get('method') or 'residual'
        self.positions = None
        if q['files'].startswith('points/'):
            d = np.genfromtxt(DATA / q['files'], delimiter=',', names=True)
            self.x, self.y = d['x'], d['y']
            self.positions = [d[n].astype(int) for n in d.dtype.names if n.startswith('position')]
            self.used = d['used'].astype(bool) if 'used' in d.dtype.names else None
        else:
            i = int(q['first_row']) - 1
            x, y = read_points(q['files'])
            self.x, self.y = x[i:i + int(q['points'])], y[i:i + int(q['points'])]
        self.stretches = [tuple(int(v) for v in s.split('-')) for s in q['origin_numbers'].split('; ')]
        self.smoothed, self.gaps, self.row = q['smoothed_over_5'], q['points_missing_in_figure'] == 'yes', q


CURVES = {q['id']: Curve(q) for q in csv.DictReader(open(DATA / 'affected_curves.csv'))}


def of_paper(key):
    return [c for c in CURVES.values() if c.id.startswith(key + '_')]


def align(y, start, smoothed=False, search=0):
    """Correlation r, offset s (U[s+i] belongs to y[i]) and scale a, from the residuals. start: position of the first number."""
    R = RSMOOTH if smoothed else RU
    ry = lres(y)[3:-3]
    best = None
    for s in range(start - 1 - search, start + search):
        ru = R[s + 3:s + len(y) - 3]
        r = np.corrcoef(ry, ru)[0, 1]
        if best is None or abs(r) > abs(best[0]):
            best = r, s, np.dot(ry, ru) / np.dot(ru, ru)
    return best


def fit_positions(c):
    """For rows with positions per point: least-squares fit of the residual of the curve by the residuals of its Origin numbers
    (points more than 4 robust standard deviations from the fit are left out, five rounds). Returns r."""
    V = DERIV if c.numbers == 'derivative' else U
    cols = [lres(V[p - 1])[3:-3] for p in c.positions]
    if c.method == 'scaled residual':
        u = cols[0]
        return np.corrcoef(white(c.y), u)[0, 1]
    e = lres(c.y)[3:-3]
    X = np.c_[tuple(cols)]
    if c.used is not None:
        ok = np.array([c.used[i:i + 7].all() for i in range(len(c.y) - 6)])
        e, X = e[ok], X[ok]
        q = np.linalg.lstsq(X, e - e.mean(), rcond=None)[0]
        return np.corrcoef(X @ q, e)[0, 1]
    w = np.ones(len(e), bool)
    for _ in range(5):
        q = np.linalg.lstsq(X[w], e[w], rcond=None)[0]
        r = e - X @ q
        w = np.abs(r) < 4 * 1.4826 * np.median(np.abs(r)) + 1e-9
    return np.corrcoef(X @ q, e)[0, 1]


def fit_stretches(c):
    """Least-squares fit of the residual of a curve by its stretches of random numbers. Returns residual, fit, amplitudes, r."""
    ry = lres(c.y)[3:-3]
    m = len(ry)
    cols = []
    for k, (a, _) in enumerate(c.stretches):
        sm = c.smoothed == 'yes' or (c.smoothed == 'last set only' and k == len(c.stretches) - 1)
        cols.append((RSMOOTH if sm else RU)[a + 2:a + 2 + m])
    A = np.c_[np.array(cols).T, np.ones(m)]
    q = np.linalg.lstsq(A, ry, rcond=None)[0]
    return ry, A @ q, q[:-1], np.corrcoef(ry, A @ q)[0, 1]


def windows(c, w=40, step=20):
    """For curves with points missing from the figure file: best position of each window of w points inside the listed stretches."""
    d, out = lres(c.y), []
    for i in range(3, len(d) - w - 2, step):
        q = d[i:i + w] - d[i:i + w].mean()
        best = None
        for a, b in c.stretches:
            for s in range(a - 1, b - w + 1):
                u = RU[s:s + w] - RU[s:s + w].mean()
                r = q @ u / np.sqrt((q @ q) * (u @ u))
                if best is None or abs(r) > abs(best[0]):
                    best = r, s, i, (q @ u) / (u @ u)
        out.append(best)
    return out


def slide_scan(y, a, smoothed=False, positions=50000):
    """Scatter that remains after subtracting a * (random numbers) for every possible first position, at fixed scale a,
    and the scatter with nothing subtracted."""
    ry = lres(y)[3:-3]
    n = len(ry)
    ry = ry - ry.mean()
    R = (RSMOOTH if smoothed else RU)[3:positions + n + 3]
    cov = fftconvolve(R, ry[::-1], mode='valid')[:positions] / n
    c1, c2 = np.r_[0, np.cumsum(R)], np.r_[0, np.cumsum(R * R)]
    m = (c1[n:n + positions] - c1[:positions]) / n
    v = (c2[n:n + positions] - c2[:positions]) / n - m * m
    return np.sqrt(np.maximum(ry.var() + a * a * v - 2 * a * cov, 0)), ry.std()


def source_data(sheet):
    """Sheet of the Source Data workbook of Nat. Commun. 11, 3291 (2020)."""
    import xlrd
    return xlrd.open_workbook(DATA / 'deposited' / '41467_2020_16987_MOESM3_ESM.xls').sheet_by_name(sheet)


def save(fig, name):
    FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG / f'{name}.pdf', metadata={'CreationDate': None})
    plt.close(fig)


def zoombox(axA, axB, x0, x1, y0, y1, color='C1'):
    """Mark a region on axA and connect it to axB."""
    axA.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fill=False, ec=color, lw=1.2, zorder=5))
    for a, b in (((x1, y1), (0, 1)), ((x1, y0), (0, 0))):
        axB.add_artist(ConnectionPatch(xyA=a, coordsA=axA.transData, xyB=b, coordsB=axB.transAxes, color=color, lw=.8, alpha=.8))
    for sp in axB.spines.values():
        sp.set_edgecolor(color); sp.set_visible(True)


def decomp(ax, x, y, sub, clean, sublabel, toplabel='published'):
    """Published (gray) minus the numbers subtracted (red) equals the difference (blue), stacked."""
    H = max(np.ptp(y), np.ptp(sub), np.ptp(clean)); gap = 0.7 * H; top = 0; yl = []
    for v, lab, c, sty in ((y, toplabel, '0.3', 'o-'), (sub, sublabel, 'C3', 'o-'), (clean, 'difference (smooth)', 'C0', '-')):
        off = top - gap - v.max()
        ax.plot(x, v + off, sty, ms=2.4, lw=.5 if sty == 'o-' else 1.6, color=c)
        ax.text(x.min(), top - 0.12 * gap, lab, va='top', ha='left', fontsize=7.2, color=c)
        yl.append(off + v.mean()); top = off + v.min()
    xl = x.min() - 0.03 * np.ptp(x)
    ax.text(xl, (yl[0] + yl[1]) / 2, '−', ha='right', va='center', fontsize=13)
    ax.text(xl, (yl[1] + yl[2]) / 2, '=', ha='right', va='center', fontsize=13)
    ax.set_ylim(top - 0.1 * H, 0.05 * H); ax.set_yticks([]); ax.spines['left'].set_visible(False)
    ax.set_xlim(x.min() - 0.08 * np.ptp(x), x.max() + 0.02 * np.ptp(x))


def thousands(ax):
    ax.set_xlim(0, 50000); ax.set_xticks(range(0, 50001, 10000)); ax.set_xticklabels(['0', '10', '20', '30', '40', '50'])
    ax.set_xlabel('first value subtracted (thousands)'); ax.set_ylabel('scatter (relative)')
