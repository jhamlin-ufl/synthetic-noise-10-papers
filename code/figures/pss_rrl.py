"""f10_pssmix: one published curve of pss RRL 2018, Fig. 2(c), is a weighted average of two others. f8_reuse: two curves of APL 2015 in pss RRL 2018.
Neither figure uses random numbers."""
import sys; sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parents[1]))
from common import *

PSS, APL = '2018_pssRRL_13_1800223/fig2_line_{:03d}.csv', '2015_APL_106_142601/fig2_line_{:03d}.csv'
Y = {p: read_points(PSS.format(16 + k))[1] for k, p in enumerate('-3 -6 -10 -12 -14 -17 -20 -26'.split())}          # 102 MHz, powers in dBm
A, B, t = Y['-14'], Y['-26'], np.arange(253)
for p, w in (('-17', 2 / 3), ('-20', 1 / 3)):
    e = Y[p] - w * A - (1 - w) * B; print(f'{p} dBm = {w:.3f} (-14 dBm) + {1 - w:.3f} (-26 dBm): remainder {e.std():.3f} pt, largest {abs(e - e.mean()).max():.3f} pt')
w = slice(60, 120); mix = 2 / 3 * A + B / 3; off = (Y['-17'] - mix).mean(); fig, ax = plt.subplots(1, 3, figsize=(FW, 2.9))
for p, c, o in (('-14', 'C1', 6), ('-26', 'C0', -6)): ax[0].plot(t[w], Y[p][w] - Y[p][w].mean() + o, '-', lw=.9, color=c)
ax[0].set_title('(a) two published curves', loc='left'); ax[0].text(.97, .97, '−14 dBm', color='C1', transform=ax[0].transAxes, ha='right', va='top', fontsize=8); ax[0].text(.03, .03, '−26 dBm', color='C0', transform=ax[0].transAxes, fontsize=8)
ax[1].plot(t[w], Y['-17'][w] - off - mix[w].mean(), 'o', ms=3.2, color='.35', label='published −17 dBm'); ax[1].plot(t[w], mix[w] - mix[w].mean(), '-', lw=1, color='C3', label='⅔ (−14 dBm) + ⅓ (−26 dBm)')
ax[1].set_title('(b) a third published curve', loc='left'); lo, hi = ax[1].get_ylim(); ax[1].set_ylim(lo, hi + .45 * (hi - lo)); ax[1].legend(fontsize=7, frameon=False, loc='upper left', handlelength=1.2)
ax[2].plot(t, lres(Y['-17']), '-', lw=.6, color='.65'); ax[2].plot(t, Y['-17'] - mix - off, '-', lw=1, color='C3'); ax[2].set_ylim(-3.2, 5); ax[2].set_title('(c) enlarged', loc='left')
ax[2].text(.03, .97, 'noise of the −17 dBm curve', transform=ax[2].transAxes, fontsize=7, color='.4', va='top'); ax[2].text(.03, .89, '(b): points minus average', transform=ax[2].transAxes, fontsize=7, color='C3', va='top')
for q in ax: q.set_xlabel('point number')
ax[0].set_ylabel('plot units'); fig.tight_layout(w_pad=.8); save(fig, 'f10_pssmix')

fig, ax = plt.subplots(1, 2, figsize=(FW, 2.6))
for a, k8, k5, lab in zip(ax, (23, 31), (3, 4), ('102 MHz', '307 MHz')):
    y8, y5 = read_points(PSS.format(k8))[1], read_points(APL.format(k5))[1]; best = None
    for k in range(len(y5) - len(y8) + 1):
        q = np.polyfit(y5[k:k + len(y8)], y8, 1); e = np.std(y8 - np.polyval(q, y5[k:k + len(y8)]))
        if best is None or e < best[0]: best = e, k, q
    e, k, q = best; print(f'{lab}: APL 2015 points {k + 1}-{k + len(y8)} times {q[0]:.3f}: remainder {e:.3f} pt of {np.ptp(y8):.0f} pt')
    a.plot(y8, '-', color='#EE7733', lw=2.6, alpha=.7, label='pss RRL 2018'); a.plot(np.polyval(q, y5[k:k + len(y8)]), '-', color='#004488', lw=.8, label='APL 2015, flipped')
    a.set_title(lab, loc='left'); a.set_xlabel('point number (0.2 mT steps)'); a.set_ylabel('plot units'); a.legend(frameon=False, loc='upper center')
fig.tight_layout(); save(fig, 'f8_reuse')
