"""f0_cover, f0_showcase, f3_generator, f4_method, f6_pulls: introduction and method figures."""
import sys; sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parents[1]))
from common import *

s7 = source_data('Figure 7')
col = lambda c, r0, r1: np.array([s7.cell_value(r - 1, c) for r in range(r0, r1 + 1)])      # spreadsheet rows, counted from 1

# ---- the same numbers in two papers: as published, nothing fitted or subtracted
W, best = 100, None
for c in of_paper('pra2020'):
    for p in range(max(6914, c.stretches[0][0]), min(7200, c.stretches[0][1] + 2) - W):      # 1 T column: row 5 holds number 6914
        i = p - c.stretches[0][0]; a = col(7, p - 6909, p - 6909 + W - 1)
        if a.dtype.kind != 'f' or i + W > len(c.y): continue              # past the end of the column or the curve
        r = np.corrcoef(a, c.y[i:i + W])[0, 1]
        if best is None or r > best[2]: best = W, p, r, a, c.y[i:i + W], c
W, p, r, a, b, c = best; row = p - 6909; n = np.arange(p, p + W)
print('same noise in two papers:', c.id, f'numbers {p}-{p + W - 1}, rows {row}-{row + W - 1}, r = {r:.4f}')
fig, ax = plt.subplots(3, 1, figsize=(FW, 4.3), sharex=True)
for q, v, k, t in ((ax[0], a, 'C0', f'Nature Communications 2020, Source Data for Fig. 7(c): resistance at 1 T, rows {row}–{row + W - 1}'),
                   (ax[1], b, 'C2', 'Physical Review Applied 2020, Fig. 2: microwave insertion loss'),
                   (ax[2], U[p - 1:p - 1 + W], 'C3', f"Output of Origin's random-number generator, numbers {p:,}–{p + W - 1:,}")):
    q.plot(n, v, 'o-', ms=3, lw=.7, color=k); q.set_title(t, loc='left', fontsize=9.5); q.margins(x=.01)
ax[0].set_ylabel(r'$R/R_{7\,\mathrm{K}}$'); ax[1].set_ylabel('loss\n(plot units)'); ax[2].set_ylabel('value')
ax[2].set_xlabel("position in Origin's random-number sequence"); fig.align_ylabels(); fig.tight_layout(h_pad=.6)
fig.savefig(FIG / 'readme_figure.png', dpi=200, facecolor='white')          # shown in README.md
save(fig, 'f0_cover')

# ---- deposited 2 T column against numbers 7346-7428
a, u, n = col(8, 5, 87), U[7345:7428], np.arange(5, 88); lo, hi = -.0037, .0072
print(f'deposited 2 T column, rows 5-87: r = {np.corrcoef(a, u)[0, 1]:.6f}')
fig, q = plt.subplots(figsize=(FW, 2.45)); w = q.twinx(); q.set_zorder(1); w.set_zorder(2); w.patch.set_visible(False)
h1, = q.plot(n, a, 'o', ms=8, color='#F5B48A', mec='#EE7733', mew=.9); h2, = w.plot(n, u, 'o-', ms=3, lw=.6, color='#004488')
q.set_ylim(lo, hi); w.set_ylim((lo + .00325) * 100, (hi + .00325) * 100); w.set_yticks([0, .25, .5, .75, 1]); w.spines['right'].set_visible(True)
q.set_xlim(3.5, 88.5); q.set_xlabel('spreadsheet row'); q.set_ylabel(r'deposited $R/R_{7\,\mathrm{K}}$ at 2 T'); w.set_ylabel('Origin random number')
q.legend([h1, h2], ['deposited data, cells I5 to I87 (left axis)', 'Origin uniform(), values 7,346 to 7,428 (right axis)'], loc='lower center',
         bbox_to_anchor=(.5, 1), ncol=2, frameon=False, fontsize=8.5, columnspacing=1.2, handletextpad=.3)
fig.tight_layout(); save(fig, 'f0_showcase')

# ---- what adding random numbers does
fig, (a0, a1, a2) = plt.subplots(1, 3, figsize=(FW, 2.2))
a0.plot(np.arange(1, 41), U[:40], 'o-', ms=2.5, lw=.6, color='k'); a0.set_xlabel('position in the sequence'); a0.set_ylabel('random number'); a0.set_title('(a) first 40 random numbers', loc='left')
x = np.linspace(0, 10, 120); sm = 1 / (1 + np.exp(-(x - 5) * 1.4)); toy = sm + .05 * U[1000:1120]
a1.plot(x, toy, '.', ms=3, color='k'); a1.plot(x, sm + .025, '-', color='C0', lw=1); a1.set_xlabel('x'); a1.set_title('(b) added to a smooth curve', loc='left')
a2.plot(x, toy - .05 * U[1000:1120], '-', color='C0', lw=1.4); a2.plot(x, toy + .25, '.', ms=2.5, color='.55')
a2.text(.2, 1.17, 'noisy', fontsize=8.5, color='.4'); a2.text(5.3, .3, 'after subtracting\nthe random numbers', fontsize=8.5, color='C0'); a2.set_xlabel('x'); a2.set_title('(c) subtracted again', loc='left')
fig.tight_layout(w_pad=1); save(fig, 'f3_generator')

# ---- how the residual is made
c = CURVES['apl2015_2a_10.2_GHz']; x, y = c.x, c.y; r, s, a = align(y, c.stretches[0][0]); i0 = 150; w = np.arange(i0, i0 + 36); sm = savgol_filter(y, 7, 2)
fig, ax = plt.subplots(1, 2, figsize=(FW, 2.9), gridspec_kw={'width_ratios': [1, 1.6]}); leg = dict(frameon=False, fontsize=8, loc='upper center', bbox_to_anchor=(.5, -.3))
ax[0].plot(x[w], sm[w], '-', color='C1', lw=1.6, label='smooth fit'); ax[0].vlines(x[w], sm[w], y[w], color='C3', lw=1.2, label='residuals'); ax[0].plot(x[w], y[w], 'o', ms=3, color='k', label='published points', zorder=3)
ax[0].set_xlabel('magnetic field (pt)'); ax[0].set_ylabel(r'$\Delta S_{21}$ (pt)'); ax[0].legend(ncol=2, **leg); ax[0].set_title('(a) smooth fit and residuals', loc='left')
k = np.arange(i0, i0 + 60); ax[1].plot(k, lres(y)[k], 'o-', ms=2.6, lw=.6, color='k', label='residual of the published curve')
ax[1].plot(k, a * RU[s + k], '-', lw=1.6, color='C3', alpha=.75, label=f'residual of Origin random numbers {s + k[0] + 1:,}–{s + k[-1] + 1:,}, scaled')
ax[1].set_xlabel('point number along the curve'); ax[1].set_ylabel('residual (pt)'); ax[1].legend(**leg); ax[1].set_title(f'(b) all points: r = {r:.4f} over {len(y) - 6} points', loc='left')
fig.tight_layout(w_pad=1.2); save(fig, 'f4_method')

# ---- the same stretch in several papers
def panel(ax, items, p0, p1, title):
    p = np.arange(p0, p1); ax.plot(p + 1, RU[p], '-', color='C3', lw=1.4); ax.text(p0, 0, 'Origin\nrandom\nnumbers', ha='right', va='center', fontsize=8.5, color='C3')
    for j, (paper, lab) in enumerate(items, 1):
        c = next(q for q in of_paper(paper[0]) if q.panel in paper[1] and not q.gaps and len(q.stretches) == 1 and q.stretches[0][0] <= p0 + 1 and q.stretches[0][1] >= p1 - 3)
        r, s, a = align(c.y, c.stretches[0][0]); ry = lres(c.y) / a; i = p - s; ok = (i >= 3) & (i < len(ry) - 3); off = -1.25 * j
        ax.plot(p[ok] + 1, ry[i[ok]] + off, 'o-', ms=2, lw=.6, color='k'); ax.plot(p + 1, RU[p] + off, '-', color='C3', lw=.6, alpha=.35); ax.text(p0, off, lab, ha='right', va='center', fontsize=8.5)
        print('shared stretch:', c.id, f'r = {r:+.4f}')
    ax.set_xlim(p0 + 1, p1); ax.set_yticks([]); ax.spines['left'].set_visible(False); ax.set_xlabel("position in Origin's random-number sequence"); ax.set_title(title, loc='left')
fig, ax = plt.subplots(2, 1, figsize=(FW, 5.6)); pra = ('pra2019', ('Fig. 3(c)', 'Fig. 3(d)'))
panel(ax[0], [(('apl2014', ('Fig. 5',)), 'APL 2014, Fig. 5\nresistance vs T'), (('apl2015', ('Fig. 2(a)',)), 'APL 2015, Fig. 2(a)\n$\\Delta S_{21}$ vs field'), (pra, 'PR Applied 2019,\nFig. 3, dV/dI vs I')], 20440, 20520, '(a) random numbers 20,441–20,520')
panel(ax[1], [(('prb2022', ('Fig. 6(c)',)), 'PRB 2022, Fig. 6(c)\nvoltage vs current'), (('mst2015', ('Fig. 7(b)',)), 'MST 2015, Fig. 7\n$S_{21}$ vs T'), (pra, 'PR Applied 2019,\nFig. 3, dV/dI vs I')], 3666, 3726, '(b) random numbers 3,667–3,726')
fig.tight_layout(h_pad=1.2); fig.subplots_adjust(left=.2); save(fig, 'f6_pulls')
