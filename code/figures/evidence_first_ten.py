"""p_<paper>.pdf: the evidence figure of the report for one curve of each paper of version 1 (published, zoom, what is subtracted,
sliding test), and w_pra2019.pdf (all differential-resistance curves of PR Applied 2019 before and after).
Input: data/figure_inputs/first_ten_curves.npz/.csv, the matched curves of each figure in axis units, with the example curve marked
and the approximate position of its random numbers (the exact position is found again here)."""
import sys, csv, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from common import *

SG5 = savgol_filter(U, 5, 2); RSG5 = lres(SG5)
LABELS = {'apl2014': ('temperature', 'resistance', None), 'mst2015': ('temperature', r'$S_{21}$', None),
          'apl2015': ('magnetic field', r'$\Delta S_{21}$', None), 'sr2017': ('frequency', r'$\Delta S_{21}$', 'sg5'),
          'apl2018': ('current', 'voltage', None), 'pss2018': ('magnetic field', 'microwave loss', None),
          'pra2019': ('current', 'dV/dI', None), 'pra2020': ('current or frequency', 'insertion loss', None),
          'prb2022': ('current', 'transverse voltage', None)}
D = np.load(DATA / 'figure_inputs' / 'first_ten_curves.npz')
ROWS = list(csv.DictReader(open(DATA / 'figure_inputs' / 'first_ten_curves.csv')))


def align15(y, s0, R):
    """Best offset s near s0 (R[s+i] belongs to y[i]) and least-squares scale a, from the residuals."""
    ry = lres(y)[3:-3]; best = None
    for s in range(max(0, s0 - 15), s0 + 16):
        ru = R[s + 3:s + len(y) - 3]
        if len(ru) != len(ry): continue
        r = np.corrcoef(ry, ru)[0, 1]
        if best is None or abs(r) > abs(best[0]): best = (r, s, np.dot(ry, ru) / np.dot(ru, ru))
    return best


def slide_any(y, a, R, P=50000):
    ry = lres(y)[3:-3]; n = len(ry); ry = ry - ry.mean(); Rr = R[3:P + n + 3]
    cov = fftconvolve(Rr, ry[::-1], mode='valid')[:P] / n
    c1, c2 = np.r_[0, np.cumsum(Rr)], np.r_[0, np.cumsum(Rr * Rr)]
    m = (c1[n:n + P] - c1[:P]) / n; v = (c2[n:n + P] - c2[:P]) / n - m * m
    return np.sqrt(np.maximum(ry.var() + a * a * v - 2 * a * cov, 0)), ry.std()


def brk(x, y):
    j = np.where(np.abs(np.diff(x)) > 0.05 * np.ptp(x))[0] + 1
    return np.insert(x, j, np.nan), np.insert(y, j, np.nan)


stats = {}
for key, (xl, yl, var) in LABELS.items():
    G = [r for r in ROWS if r['paper'] == key]
    stream, R_ = (SG5, RSG5) if var == 'sg5' else (U, RU)
    fig = plt.figure(figsize=(FW, 4.9)); gs = fig.add_gridspec(2, 2, width_ratios=[1, 1], hspace=0.5, wspace=0.3)
    ax = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])]
    full, seen = [], []
    for i, row in enumerate(G):
        x, y = D['x|' + row['curve']], D['y|' + row['curve']]; rep = row['example'] == 'yes'
        r, s, a = align15(y, int(row['start_guess']), lres(stream))
        cl = y - a * stream[s:s + len(y)]

        def same(s2, y2):
            d = s - s2
            if abs(d) > 2: return False
            A = y[max(0, -d):]; B = y2[max(0, d):]; m = min(len(A), len(B))
            return m > 0.9 * len(y) and np.median(np.abs(A[:m] - B[:m])) < 0.01 * np.ptp(y)
        if not rep and (abs(r) < 0.5 or any(same(s2, y2) for s2, y2 in seen)): continue
        seen.append((s, y))
        c = 'C0' if rep else plt.cm.viridis(i / max(1, len(G) - 1) * .85)
        ax[0].plot(*brk(x, y), '-', lw=.9 if rep else .6, color=c, zorder=3 if rep else 2)
        full.append((x, y, cl + 0.5 * a, c))
        if rep: Rr = (r, s, a, len(y), y); XR = x
    r, s, a, n, y = Rr
    sub = a * (stream[s:s + n] - (0.5 if var is None else stream[s:s + n].mean()))
    m = n // 2; w = slice(max(0, m - 25), m + 25)
    xw, yw = XR[w], y[w]; pad = 0.15 * np.ptp(yw)
    ax[0].set_xlabel(xl); ax[0].set_yticks([]); ax[0].spines['left'].set_visible(False); ax[0].set_title('(a) as published', loc='left')
    ax[1].plot(xw, yw, 'o-', ms=2.8, lw=.6, color='C0'); ax[1].set_xlabel(xl); ax[1].set_yticks([]); ax[1].set_title('(b) zoom on the box', loc='left')
    zoombox(ax[0], ax[1], xw.min(), xw.max(), yw.min() - pad, yw.max() + pad)
    decomp(ax[2], xw, yw, sub[w], (y - sub)[w], 'Origin random numbers, smoothed' if var else f'Origin random numbers {s + w.start + 1:,}–{s + w.stop:,}')
    ax[2].set_xlabel(xl); ax[2].set_title('(c) what is subtracted', loc='left')
    sc, s0_ = slide_any(y, a, R_)
    ax[3].plot(np.arange(len(sc)), sc / s0_, '-', lw=.4, color='0.35'); ax[3].axhline(1, ls='--', color='k', lw=.8)
    ax[3].annotate(f'from value {s + 1:,}', xy=(s, sc[s] / s0_), xytext=(s + 9000 if s < 25000 else s - 17000, 0.25), fontsize=8.5, arrowprops=dict(arrowstyle='->', lw=.8))
    ax[3].set_ylim(0, max(1.7, np.percentile(sc / s0_, 99.5) * 1.08)); ax[3].set_xlim(0, 50000)
    ax[3].set_xticks([0, 10000, 20000, 30000, 40000, 50000]); ax[3].set_xticklabels(['0', '10', '20', '30', '40', '50'])
    ax[3].set_xlabel('first value subtracted (thousands)'); ax[3].set_ylabel('scatter (relative)'); ax[3].set_title('(d) sliding test', loc='left')
    save(fig, f'p_{key}')
    if key == 'pra2019':
        f2, a2 = plt.subplots(1, 2, figsize=(FW, 2.5), sharey=True)
        for x, y_, cl, c in full: a2[0].plot(*brk(x, y_), '-', lw=.6, color=c); a2[1].plot(*brk(x, cl), '-', lw=.8, color=c)
        for q, t in zip(a2, ('(a) as published', '(b) after subtracting the Origin random numbers')):
            q.set_title(t, loc='left'); q.set_xlabel(xl); q.set_yticks([]); q.spines['left'].set_visible(False)
        f2.tight_layout(); save(f2, f'w_{key}')
    others = np.delete(sc / s0_, np.arange(max(0, s - 20), s + 21))
    print(key, f'r={r:+.4f} first number {s + 1}, scatter left {sc[s] / s0_:.3f}, lowest elsewhere {others.min():.3f}')
