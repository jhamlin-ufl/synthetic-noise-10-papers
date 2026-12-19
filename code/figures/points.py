"""Check plots for the curves with a position per point (data/points/: JSNM 2015, Nat Commun 2018, J Mater Sci 2019, APL 2021, pss RRL 2023).
For each curve, the 60 points where the curve and its Origin numbers agree best: black dots, residual of the published points;
red line, the residual of the Origin numbers (or of their derivative), scaled by least squares. Writes results/figures/points_<paper>.pdf."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from common import *

OUT = RESULTS / 'figures'
OUT.mkdir(parents=True, exist_ok=True)
groups = {}
for c in CURVES.values():
    if c.positions is not None:
        groups.setdefault(c.paper, []).append(c)
for paper, cs in groups.items():
    n = len(cs); nc = 4; nr = -(-n // nc)
    fig, ax = plt.subplots(nr, nc, figsize=(FW, 1.05 * nr + .3), squeeze=False, gridspec_kw=dict(hspace=.45, wspace=.1))
    for z in ax.flat:
        z.axis('off')
    for z, c in zip(ax.flat, cs):
        V = DERIV if c.numbers == 'derivative' else U
        e = white(c.y) if c.method == 'scaled residual' else lres(c.y)[3:-3]
        X = np.c_[tuple(lres(V[p - 1])[3:-3] for p in c.positions)]
        m = X @ np.linalg.lstsq(X, e - e.mean(), rcond=None)[0]
        W = min(60, len(e))
        s = max(range(0, len(e) - W + 1, max(1, (len(e) - W) // 200 or 1)), key=lambda s: np.corrcoef(e[s:s + W], m[s:s + W])[0, 1])
        z.plot(m[s:s + W], c='C3', lw=.9); z.plot(e[s:s + W] - e[s:s + W].mean() + m[s:s + W].mean(), 'o', c='k', ms=1.6)
        z.set_title(f'{c.panel}, {c.label}', fontsize=6.5, pad=2)
    fig.suptitle(paper, fontsize=9)
    fig.savefig(OUT / f"points_{paper.replace(' ', '_')}.pdf", metadata={'CreationDate': None}); plt.close(fig)
    print(paper, n, 'curves')
