"""Nat. Commun. 11, 3291 (2020): Source Data for Figs. 7(c) and 4(b), and the published figures against them.

The row and column numbers below are 0-based, as in xlrd; the report gives spreadsheet cells."""
import sys; sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parents[1]))
from common import *

s7 = source_data('Figure 7'); rows = list(range(4, s7.nrows))
T = np.array([s7.cell_value(r, 4) for r in rows[:286]]); k = np.arange(286)
y5 = np.array([s7.cell_value(r, 11) for r in rows[:286]])   # 5 T column
A5 = 0.0100; S5 = 8641; ST = 802
clean5 = y5 - A5 * U[S5 + k]

# ---------- 5 T column ----------
fig = plt.figure(figsize=(FW, 4.9)); gs = fig.add_gridspec(2, 2, hspace=0.5, wspace=0.3)
ax = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])]
ax[0].plot(T, y5, '.', ms=2.2, color='0.3')
ax[0].set_xlabel('temperature (K)'); ax[0].set_ylabel(r'$R/R_{7\,\mathrm{K}}$'); ax[0].set_title('(a) deposited 5 T column', loc='left')
z = np.where((T > 5.4) & (T < 6.2))[0]
ax[1].plot(T[z], y5[z], 'o-', ms=2.8, lw=.6, color='0.4'); ax[1].set_xlabel('temperature (K)')
ax[1].set_title('(b) zoom on the box', loc='left')
pad = 0.15 * np.ptp(y5[z]); zoombox(ax[0], ax[1], T[z].min(), T[z].max(), y5[z].min() - pad, y5[z].max() + pad)
decomp(ax[2], T[z], y5[z], A5 * U[S5 + k[z]], clean5[z], f'0.010 × random numbers {S5 + z[0] + 1:,}–{S5 + z[-1] + 1:,}', 'deposited')
ax[2].set_xlabel('temperature (K)'); ax[2].set_title('(c) what is subtracted', loc='left')
sc, s0 = slide_scan(y5, A5)
ax[3].plot(np.arange(len(sc)), sc / s0, '-', lw=.5, color='0.35')
ax[3].axhline(1, ls='--', color='k', lw=.8); ax[3].text(500, 0.95, 'nothing subtracted', fontsize=8.5, va='top')
ax[3].annotate(f'values {S5 + 1:,}–{S5 + 286:,}', xy=(S5, sc[S5] / s0), xytext=(13000, 0.3), fontsize=8.5,
               arrowprops=dict(arrowstyle='->', lw=.8))
ax[3].set_ylim(0, 1.7); ax[3].set_xticks([0, 10000, 20000, 30000, 40000, 50000]); ax[3].set_xticklabels(['0', '10', '20', '30', '40', '50']); ax[3].set_xlabel('first value subtracted (thousands)'); ax[3].set_ylabel('scatter (relative)')
ax[3].set_title('(d) sliding test', loc='left')
save(fig, 'f1_key')
print('5T scatter before', s0, 'after', sc[S5], 'ratio', sc[S5] / s0, 'median elsewhere', np.median(sc / s0), 'zoom rows', z[0] + 5, z[-1] + 5)

# ---------- temperature column ----------
cleanT = T - 0.010 * U[ST + k]
fig = plt.figure(figsize=(FW, 4.7)); gs = fig.add_gridspec(2, 2, hspace=0.55, wspace=0.36)
ax = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])]
ax[0].plot(k[1:], 1e3 * np.diff(T), 'o', ms=2, color='0.55', label='deposited')
ax[0].plot(k[1:], 1e3 * np.diff(cleanT), '-', color='C0', lw=1.6, label='after subtraction')
ax[0].set_ylim(5, 42); ax[0].set_xlabel('row'); ax[0].set_ylabel('step to next row (mK)'); ax[0].legend(frameon=False, loc='upper right', ncol=1, fontsize=7.5, handlelength=1.2, borderaxespad=0.2)
ax[0].set_title('(a) steps between rows', loc='left')
w = slice(0, 50); dev = T - 1.545 - 0.020 * k
ax[1].plot(k[w], 1e3 * dev[w], 'o', ms=3.2, color='0.45', label='deposited − 20 mK grid')
ax[1].plot(k[w], 10 * U[ST + k[w]], '-', lw=1.0, color='C3', label='0.010 K × numbers 803–852')
ax[1].set_ylim(-1, 21); ax[1].set_yticks([0, 5, 10, 15]); ax[1].set_xlim(-3, 52); ax[1].set_xlabel('row'); ax[1].set_ylabel('mK'); ax[1].legend(frameon=False, loc='upper right', fontsize=7.5, ncol=1, handlelength=1.2, borderaxespad=0.2)
ax[1].set_title('(b) first 50 rows: the two coincide', loc='left')
d = cleanT - 0.020 * k
ax[2].plot(k, 1e3 * (d - 1.545), 'o', ms=2, color='C0')
ax[2].plot(k, 1e3 * dev, 'o', ms=2, color='0.6', zorder=0); ax[2].set_ylim(-1.5, 17); ax[2].set_xlabel('row'); ax[2].set_ylabel('mK')
ax[2].text(4, 15.6, 'before subtraction', fontsize=8, color='0.4', va='top'); ax[2].text(4, 13.4, 'after subtracting the random numbers:\nzero to within 0.005 mK', fontsize=8, color='C0', va='top')
ax[2].set_title('(c) all 286 rows, minus 20 mK grid', loc='left')
scT, sT0 = slide_scan(T, 0.010)
ax[3].plot(np.arange(len(scT)), scT / sT0, '-', lw=.5, color='0.35'); ax[3].axhline(1, ls='--', color='k', lw=.8)
ax[3].annotate(f'values {ST + 1:,}–{ST + 286:,}', xy=(ST, scT[ST] / sT0), xytext=(6000, 0.3), fontsize=8.5, arrowprops=dict(arrowstyle='->', lw=.8))
ax[3].set_ylim(0, 1.7); ax[3].set_xticks([0, 10000, 20000, 30000, 40000, 50000]); ax[3].set_xticklabels(['0', '10', '20', '30', '40', '50']); ax[3].set_xlabel('first value subtracted (thousands)'); ax[3].set_ylabel('scatter (relative)')
ax[3].set_title('(d) sliding test', loc='left')
save(fig, 'f2_tcol')
print('T: max |remainder - 1.545| (mK)', 1e3 * np.abs(d - 1.545).max(), 'scatter ratio', scT[ST] / sT0)

# ---------- where the Source Data columns sit in the sequence ----------
fig, a3 = plt.subplots(figsize=(FW, 1.6))
segs = [(ST, ST + 286, 'T column', 'C2')] + [(6481 + 432 * j, 6481 + 432 * j + 432, lab, 'C0') for j, lab in enumerate(['0.5', '1', '2', '3', '4', '5', '6', '7', '8', '9 T'])] + \
       [(10964, 11041, '4(b) without notch', 'C3'), (11047, 11124, '4(b) with notch', 'C1')]
for i, (a, b, lab, c) in enumerate(segs):
    a3.add_patch(Rectangle((a, 0), b - a, 1, color=c, alpha=.75 if i % 2 else .5, lw=0))
    if lab in ('T column',): a3.text((a + b) / 2, 1.15, 'temperature\ncolumn, Fig. 7(c)', ha='center', fontsize=8.5, va='bottom')
    elif len(lab) <= 4: a3.text((a + b) / 2, 0.5, lab, ha='center', va='center', fontsize=8, color='w')
a3.text(8640, 1.15, 'ten field columns of Fig. 7(c), 432 values each', ha='center', fontsize=8.5, va='bottom')
a3.text(11250, 0.5, 'Fig. 4(b),\nwithout and\nwith notch', fontsize=8.5, va='center')
a3.set_xlim(0, 13300); a3.set_ylim(0, 2.3); a3.set_yticks([]); a3.spines['left'].set_visible(False)
a3.set_xlabel('position in Origin\'s random-number sequence')
fig.tight_layout(); save(fig, 'f3_positions')

# ---------- Fig. 4(b): mirror pairs and round numbers ----------
s4 = source_data('Figure 4'); r4 = np.arange(8, s4.nrows)
Bf = np.array([s4.cell_value(i, 8) for i in r4]); v = np.array([s4.cell_value(i, 9) for i in r4]); vn = np.array([s4.cell_value(i, 10) for i in r4])
g = v + 0.01997 * U[10956 + r4] - 0.0100
fig, ax = plt.subplots(1, 3, figsize=(FW, 2.9))
LK = dict(frameon=False, loc='lower left', bbox_to_anchor=(-.04, 1.0), fontsize=7.5, handletextpad=.2, borderaxespad=.2)
ax[0].plot(Bf, v, 'o', ms=2.5, color='C0', label='without notch'); ax[0].plot(Bf, vn, 's', ms=2.2, color='C3', label='with notch')
ax[0].set_xlabel('B (mT)'); ax[0].set_ylabel(r'$I_c$ (µA)'); ax[0].legend(**LK); ax[0].set_title('(a) Source Data', loc='left', pad=32)
lo = np.abs(Bf) <= 8
for m, mk, c, lab in ((lo & (Bf >= 0), 'o', 'C0', '+B'), (lo & (Bf <= 0), 'x', 'k', '−B')):
    kw = dict(mfc='none') if mk == 'o' else {}
    ax[1].plot(np.abs(Bf[m]), g[m], mk, ms=6, color=c, label=f'value at {lab}', **kw)
ax[1].set_xlabel('|B| (mT)'); ax[1].set_ylabel(r'$I_c$ base (µA)'); ax[1].legend(**LK); ax[1].set_title('(b) +B and −B agree', loc='left', pad=32)
hi = np.abs(Bf) >= 9
ax[2].plot(Bf[hi], 1e3 * (v - np.round(v, 1))[hi], 'o', ms=2.5, color='0.6', label='deposited')
ax[2].plot(Bf[hi], 1e3 * (g - np.round(g, 1))[hi], 'o', ms=2.5, color='C3', label='random numbers removed')
ax[2].set_ylim(-60, 60); ax[2].set_xlabel('B (mT)'); ax[2].set_ylabel('offset from 0.1 µA grid (nA)'); ax[2].legend(**LK)
ax[2].set_title('(c) |B| ≥ 9 mT', loc='left', pad=32)
fig.tight_layout(w_pad=1.0); save(fig, 'f5_fig4b')
dlo = {b: (g[Bf == -b][0], g[Bf == b][0], v[Bf == -b][0], v[Bf == b][0]) for b in range(9)}
for b, t in dlo.items(): print('B', b, ['%.4f' % q for q in t])

# ---------- published figures against the deposited columns, Fig. 7(c) ----------
cells = lambda c: np.array([v if isinstance(v := s7.cell_value(r, c), float) else np.nan for r in rows[:286]])
start = {lab: 6481 + 432 * j for j, lab in enumerate(['0.5', '1', '2', '3', '4', '5', '6', '7', '8', '9'])}       # 0-based offset of row 5 in each column


def figure_points(pattern, dep, clean):
    """The exported curve that belongs to a deposited column: same number of points, matched on the column without random numbers.
    Returns its values in units of the column."""
    best = None
    for f in sorted((DATA / 'papers' / '2020_NatCommun_11_3291').glob(pattern)):
        x, y = read_points(f'2020_NatCommun_11_3291/{f.name}')
        if len(y) != len(dep): continue
        y = y[np.argsort(x, kind='stable')]; q = np.polyfit(clean, y, 1); e = np.std((y - np.polyval(q, clean)) / q[0])
        if q[0] > 0 and (best is None or e < best[0]): best = e, (y - q[1]) / q[0], f.name
    return best


D = {}
for lab, s in start.items():
    v = cells(6 + list(start).index(lab)); ok = np.isfinite(v); dep = v[ok]; clean = dep - .01 * U[s + np.where(ok)[0]]
    D[lab] = (T[ok], dep, clean, figure_points('fig6_markers_*.csv', dep, clean), figure_points('journal_p8_markers_*.csv', dep, clean))
    print(lab, 'T:', len(dep), 'values; arXiv', D[lab][3] and (D[lab][3][2], round(1e3 * D[lab][3][0], 2)), 'journal', D[lab][4] and (D[lab][4][2], round(1e3 * D[lab][4][0], 2)))
Tk, dep, clean, ar, jo = D['5']
fig, ax = plt.subplots(1, 2, figsize=(FW, 2.9), gridspec_kw={'width_ratios': [1.4, 1]}); LG = dict(frameon=False, fontsize=7.5, loc='lower left', bbox_to_anchor=(-.02, 1), borderaxespad=.2)
ax[0].plot(Tk, 1e3 * (ar[1] - dep + (dep - clean).mean()), 'o', ms=2, color='0.6', label='figure minus deposited column'); ax[0].plot(Tk, 1e3 * (ar[1] - clean), 'o', ms=2, color='C0', label='figure minus column with Origin random numbers removed')
ax[0].set_xlabel('temperature (K)'); ax[0].set_ylabel(r'difference in $R/R_{7\,\mathrm{K}}$ ($10^{-3}$)'); ax[0].legend(handletextpad=.2, **LG); ax[0].set_ylim(-9, 9); ax[0].set_title('(a) 5 T curve', loc='left', pad=32)
L = [q for q in D if D[q][3]]; sd = lambda q, k: 1e3 * np.std(D[q][3][1] - D[q][k]); i = np.arange(len(L))
ax[1].bar(i - .2, [sd(q, 1) for q in L], .4, color='0.6', label='deposited'); ax[1].bar(i + .2, [sd(q, 2) for q in L], .4, color='C0', label='Origin random numbers removed')
ax[1].set_xticks(i); ax[1].set_xticklabels(L); ax[1].set_xlabel('field (T)'); ax[1].set_ylabel(r'scatter of difference ($10^{-3}$)'); ax[1].legend(**LG); ax[1].set_title('(b) all curves', loc='left', pad=32)
fig.tight_layout(w_pad=1.2); save(fig, 'f7_vector')
fig, ax = plt.subplots(1, 3, figsize=(FW, 2.5), sharey=True); m = (Tk > 5) & (Tk < 7.3)
for a, v, t, c in zip(ax, (dep, jo[1], ar[1]), ('(a) deposited data', '(b) journal figure', '(c) arXiv figure'), ('C3', 'k', 'C0')):
    a.plot(Tk[m], v[m], 'o-', ms=2.2, lw=.5, color=c); a.set_title(t, loc='left'); a.set_xlabel('temperature (K)')
ax[0].set_ylabel(r'$R/R_{7\,\mathrm{K}}$ at 5 T'); fig.tight_layout(); save(fig, 'f7_threeway')
