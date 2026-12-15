"""p_<paper>.pdf: evidence figure for one curve per paper. w_pra2019.pdf: all differential-resistance curves before and after.
   all_<paper>.pdf: a short excerpt of every affected curve."""
import sys; sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parents[1]))
from common import *

# key: panels drawn in (a), example curve (by position of its first number), x label
EXAMPLE = {
    'apl2014': (('Fig. 5',), 15423, 'temperature'), 'mst2015': (('Fig. 7(b)',), 4427, 'temperature'),
    'apl2015': (('Fig. 2(a)',), 21756, 'magnetic field'), 'sr2017': (('Suppl. Fig. 7',), 9099, 'frequency'),
    'apl2018': (('Fig. 3(b)',), 12735, 'current'), 'pss2018': (None, 20343, 'magnetic field'),
    'pra2019': (('Fig. 3(c)', 'Fig. 3(d)'), 2405, 'current'), 'pra2020': (None, 5941, 'current or frequency'),
    'prb2022': (('Fig. 6(c)',), 3606, 'current')}


def breaks(x, y):
    j = np.where(np.abs(np.diff(x)) > 0.05 * np.ptp(x))[0] + 1
    return np.insert(x, j, np.nan), np.insert(y, j, np.nan)


def evidence(key):
    panels, first, xl = EXAMPLE[key]
    G = [c for c in of_paper(key) if not c.gaps and (panels is None or c.panel in panels)]
    ex = max((c for c in G if c.stretches[0][0] == first and len(c.stretches) == 1), key=lambda c: fit_stretches(c)[3])
    sm = ex.smoothed == 'yes'
    fig = plt.figure(figsize=(FW, 4.9)); gs = fig.add_gridspec(2, 2, hspace=.5, wspace=.42)
    ax = [fig.add_subplot(gs[i, j]) for i in (0, 1) for j in (0, 1)]
    for i, c in enumerate(G):
        col = 'C0' if c is ex else plt.cm.viridis(i / max(1, len(G) - 1) * .85)
        ax[0].plot(*breaks(c.x, c.y), '-', lw=.9 if c is ex else .6, color=col, zorder=3 if c is ex else 2)
    x, y = ex.x, ex.y
    r, s, a = align(y, first, sm)
    st = (SMOOTH if sm else U)[s:s + len(y)]
    sub = a * (st - (st.mean() if sm else .5))
    m = len(y) // 2; w = slice(max(0, m - 25), m + 25)
    xw, yw = x[w], y[w]; pad = .15 * np.ptp(yw)
    ax[0].set_xlabel(xl); ax[0].set_yticks([]); ax[0].spines['left'].set_visible(False); ax[0].set_title('(a) as published', loc='left')
    ax[1].plot(xw, yw, 'o-', ms=2.8, lw=.6, color='C0'); ax[1].set_xlabel(xl); ax[1].set_yticks([]); ax[1].set_title('(b) zoom on the box', loc='left')
    zoombox(ax[0], ax[1], xw.min(), xw.max(), yw.min() - pad, yw.max() + pad)
    decomp(ax[2], xw, yw, sub[w], (y - sub)[w], 'Origin random numbers, smoothed' if sm else f'Origin random numbers {s + w.start + 1:,}–{s + w.stop:,}')
    ax[2].set_xlabel(xl); ax[2].set_title('(c) what is subtracted', loc='left')
    sc, s0 = slide_scan(y, a, sm)
    ax[3].plot(sc / s0, '-', lw=.4, color='.35'); ax[3].axhline(1, ls='--', color='k', lw=.8)
    ax[3].annotate(f'from value {s + 1:,}', xy=(s, sc[s] / s0), xytext=(s + 9000 if s < 25000 else s - 17000, .25), fontsize=8.5, arrowprops=dict(arrowstyle='->', lw=.8))
    ax[3].set_ylim(0, max(1.7, np.percentile(sc / s0, 99.5) * 1.08)); thousands(ax[3]); ax[3].set_title('(d) sliding test', loc='left')
    save(fig, f'p_{key}')
    print(f'{ex.paper:16s} {ex.panel} {ex.label}: r={r:+.4f}, first number {s + 1}, scatter left {sc[s] / s0:.3f}, best elsewhere {np.delete(sc / s0, range(max(0, s - 20), s + 21)).min():.3f}')


def before_after():
    G = [c for c in of_paper('pra2019') if c.panel in ('Fig. 3(c)', 'Fig. 3(d)')]
    fig, ax = plt.subplots(1, 2, figsize=(FW, 2.5), sharey=True)
    for i, c in enumerate(G):
        r, s, a = align(c.y, c.stretches[0][0]); col = plt.cm.viridis(i / (len(G) - 1) * .85)
        ax[0].plot(*breaks(c.x, c.y), '-', lw=.6, color=col); ax[1].plot(*breaks(c.x, c.y - a * (U[s:s + len(c.y)] - .5)), '-', lw=.8, color=col)
    for q, t in zip(ax, ('(a) as published', '(b) Origin random numbers subtracted')):
        q.set_title(t, loc='left'); q.set_xlabel('current'); q.set_yticks([]); q.spines['left'].set_visible(False)
    fig.tight_layout(); save(fig, 'w_pra2019')


def excerpt(c, w=45):
    """The w points where curve and random numbers agree best."""
    if c.gaps:
        r, s, i, a = max(windows(c), key=lambda t: abs(t[0])); d = lres(c.y)[i:i + 40]; u = RU[s:s + 40]
        return d, a * (u - u.mean()) + d.mean()
    ry, f, _, _ = fit_stretches(c)
    i = max(range(0, len(ry) - w, 5), key=lambda i: np.corrcoef(ry[i:i + w], f[i:i + w])[0, 1])
    return ry[i:i + w], f[i:i + w]


def nice(c):
    t = c.label
    if 'dBm' in t: return t.replace(', -', ', −')
    return t.replace('j < 0', '$j<0$').replace('uA', 'µA').replace('MA/cm2', 'MA/cm²').replace(' deg', '°')


def gallery(key):
    E = sorted(of_paper(key), key=lambda c: c.panel); n = len(E)
    nc = 5 if n > 24 else 4 if n > 2 else n; nr = -(-n // nc); h = .62 if n > 40 else .85 if n > 12 else 1.05
    fig, ax = plt.subplots(nr, nc, figsize=(FW if nc > 1 else 3.4, nr * h + .1), squeeze=False)
    for a in ax.flat: a.axis('off')
    for a, c in zip(ax.flat, E):
        b, f = excerpt(c)
        a.plot(f, '-', color='C3', lw=1.5, alpha=.8); a.plot(b, 'o', ms=1.5, color='k')
        p = c.panel.replace('Suppl. ', '') + ', ' if len({q.panel for q in E}) > 1 and n < 40 else ''
        a.set_title(p + nice(c), fontsize=6.2 if nc >= 4 else 8, pad=1.5)
    fig.tight_layout(h_pad=.25, w_pad=.5)
    if key == 'apl2014': fig.savefig(FIG / 'readme_figure.png', dpi=200, facecolor='white')          # shown in README.md
    save(fig, f'all_{key}')


for k in EXAMPLE: evidence(k); gallery(k)
before_after()
