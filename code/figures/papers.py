"""all_<paper>.pdf: a short excerpt of every affected curve of the papers of version 1. The evidence figures p_<paper>.pdf are drawn by evidence_first_ten.py."""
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
    save(fig, f'all_{key}')


for k in EXAMPLE: gallery(k)
