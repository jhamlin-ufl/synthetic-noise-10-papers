"""Recompute the correlation of every affected curve with Origin's random numbers and compare with data/affected_curves.csv.

For curves with missing points the value is the median over the windows of 40 points that match (|r| > 0.8); the counts are given too.
"""
import csv
from common import *

bad = 0
RESULTS.mkdir(exist_ok=True)
with open(RESULTS / 'correlations.csv', 'w', newline='') as fh:
    w = csv.writer(fh); w.writerow(['id', 'correlation', 'listed', 'windows matched', 'windows'])
    for c in CURVES.values():
        listed = float(c.row['correlation'])
        if c.positions is not None:
            r, info = fit_positions(c), ('', '')
        elif c.gaps:
            q = windows(c); hit = [abs(t[0]) for t in q if abs(t[0]) > .8]; r, info = np.median(hit) if hit else 0, (len(hit), len(q))
        else:
            r, info = fit_stretches(c)[3], ('', '')
        ok = abs(r - listed) < .002; bad += not ok
        w.writerow([c.id, f'{r:.4f}', f'{listed:.4f}', *info])
        if c.gaps or not ok: print(f'{c.id:45s} {r:.4f} listed {listed:.4f}', *info, '' if ok else '<-- differs')
print(len(CURVES), 'curves,', bad, 'differ from the table')
