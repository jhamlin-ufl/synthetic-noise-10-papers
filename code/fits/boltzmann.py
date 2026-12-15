"""PR Applied 13, 024012 (2020), Fig. 2: the 24 solid curves as a constant plus one or two Boltzmann steps (plus a straight line in panels a-d).

Writes results/boltzmann.csv, report/tables/tab_boltz.tex, f9_boltz.pdf and f9_all24.pdf.
The 0 dB level and the dB scale come from the axis ticks of the figure; the random numbers are subtracted about their mean value 0.5."""
import sys; sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parents[1]))
from common import *
from scipy.optimize import least_squares

TICKS = {'a': (600.25, 781.69), 'b': (600.25, 781.69), 'c': (373.44, 554.89), 'd': (373.44, 554.89), 'e': (73.92, 268.32), 'f': (73.92, 268.32)}   # y of 0 and 6 dB


def design(q, x, line):
    k = len(q) // 2
    return np.array([np.ones(len(x))] + [1 / (1 + np.exp(np.clip(-(x - q[2 * i]) / q[2 * i + 1], -50, 50))) for i in range(k)] + ([x] if line else [])).T


def fit(x, g, k, line):
    f = lambda q: (A := design(q, x, line)) @ np.linalg.lstsq(A, g, rcond=None)[0] - g
    first = [(v,) for v in np.linspace(.1, 2.4, 8)] if k == 1 else [(u, v) for u in (.15, .45, .8, 1.2) for v in (1., 1.4, 1.9, 2.3)]
    best = min((least_squares(f, np.ravel([[v, .1 if line else .2] for v in c]), bounds=(np.tile([-.5, .03], k), np.tile([3.5, .5], k))) for c in first), key=lambda r: r.cost)
    return best.x, np.linalg.lstsq(design(best.x, x, line), g, rcond=None)[0], best.fun.std()


def rounded(x, g, q, line):
    """Misfit with every center and width rounded to 0.01, heights to 0.1 dB, slope to 0.2 dB/mA; only the constant is free."""
    q = np.round(q, 2); c = np.linalg.lstsq(design(q, x, line), g, rcond=None)[0]; k = len(q) // 2
    c[1:1 + k] = np.round(c[1:1 + k], 1)
    if line: c[-1] = np.round(c[-1] / .2) * .2
    e = g - design(q, x, line)[:, 1:] @ c[1:]; return (e - e.mean()).std()


OUT = []
for c in of_paper('pra2020'):
    p = c.panel[-2]; line = p in 'abcd'; y0, y6 = TICKS[p]; n = len(c.y); x = .01 * np.arange(n) + (0 if line else .05)       # mA or GHz
    Y = (c.y - y0) / (y6 - y0) * 6; s = c.stretches[0][0] - 1; a = np.polyfit(RU[s + 3:s + n - 3], lres(Y)[3:-3], 1)[0]; g = Y - a * (U[s:s + n] - .5)
    one, two = fit(x, g, 1, line), fit(x, g, 2, line); q, co, sd = two if two[2] < .5 * one[2] else one; k = len(q) // 2
    o = sorted(range(k), key=lambda i: q[2 * i]); q = np.ravel([[q[2 * i], q[2 * i + 1]] for i in o]); co = np.r_[co[0], co[1:1 + k][o], co[1 + k:]]
    OUT.append(dict(panel=p, angle=c.label, x=x, Y=Y, g=g, a=a, q=q, c=co, k=k, sd=sd, line=line, f=design(q, x, line) @ co, rd=rounded(x, g, q, line)))
    print(f'({p}) {c.label:6s} random numbers x {a:.4f} dB, {k} step(s), misfit {sd:.4f} dB, with rounded parameters {OUT[-1]["rd"]:.4f} dB')
RESULTS.mkdir(exist_ok=True)
with open(RESULTS / 'boltzmann.csv', 'w', newline='') as fh:
    w = csv.writer(fh); w.writerow('panel,angle,random_number_scale_dB,heights_dB,centers,widths,slope_dB_per_mA,constant_dB,misfit_dB,misfit_rounded_dB'.split(','))
    for d in OUT: w.writerow([d['panel'], d['angle'], f"{d['a']:.4f}", *('; '.join(f'{v:.4f}' for v in z) for z in (d['c'][1:1 + d['k']], d['q'][::2], d['q'][1::2])), f"{d['c'][-1]:.4f}" if d['line'] else '', f"{d['c'][0]:.4f}", f"{d['sd']:.4f}", f"{d['rd']:.4f}"])
J = lambda v: ', '.join(f'{t:.3f}' for t in v)
(ROOT / 'report' / 'tables').mkdir(parents=True, exist_ok=True)
with open(ROOT / 'report' / 'tables' / 'tab_boltz.tex', 'w') as fh:
    for d in OUT:
        fh.write(f"({d['panel']}) & {d['angle'].replace(' deg', chr(36) + '^' + chr(92) + 'circ' + chr(36))} & {J(d['c'][1:1 + d['k']])} & {J(d['q'][::2])} & {J(d['q'][1::2])} & {format(d['c'][-1], '.3f') if d['line'] else '--'} & {abs(round(d['c'][0], 3)):.3f} & {d['sd']:.4f}\\\\\n"
                 + ('\\addlinespace\n' if d['angle'] == '90 deg' and d['panel'] != 'f' else ''))

d = next(q for q in OUT if q['panel'] == 'f' and q['angle'] == '0 deg'); x = d['x']; u = d['Y'] - d['g']; fig, ax = plt.subplots(1, 3, figsize=(FW, 2.7))
ax[0].plot(x, d['Y'], '-', lw=.8, color='k'); ax[0].set_title('(a) as published', loc='left')
ax[1].plot(x, d['g'], 'o', ms=3.4, color='C1', alpha=.6, mec='none', label='after subtracting'); ax[1].plot(x, d['f'], '-', lw=1, color='C0', label='Boltzmann function'); ax[1].set_title('(b) compared with formula', loc='left')
ax[1].legend(fontsize=7, frameon=False, loc='lower left', bbox_to_anchor=(0, 0), handlelength=1.2, handletextpad=.4)
for q in ax[:2]: q.set_ylim(-2.2, 6.6)
ax[2].plot(x, u, '-', lw=.6, color='.65'); ax[2].plot(x, d['g'] - d['f'], '-', lw=1, color='C0'); ax[2].set_ylim(-.13, .24); ax[2].set_title('(c) enlarged', loc='left')
ax[2].text(.03, .97, 'the random numbers subtracted', transform=ax[2].transAxes, fontsize=7, color='.4', va='top'); ax[2].text(.03, .88, '(b): points minus formula', transform=ax[2].transAxes, fontsize=7, color='C0', va='top')
for q in ax: q.set_xlabel('frequency (GHz)'); q.set_ylabel('insertion loss (dB)')
fig.tight_layout(w_pad=1); save(fig, 'f9_boltz')

C = {'0 deg': '#1b3a8c', '30 deg': '#2a8c3c', '60 deg': '#f0902a', '90 deg': '#d62728'}; fig, ax = plt.subplots(3, 2, figsize=(FW, 7.6))
for a, p in zip(ax.flat, 'abcdef'):
    for d in (q for q in OUT if q['panel'] == p):
        a.plot(d['x'][::4], d['g'][::4], 'o', ms=3.6, mfc='none', mew=.7, color=C[d['angle']], label=d['angle'].replace(' deg', '°')); a.plot(d['x'], d['f'], '-', lw=.9, color='k')
    a.set_title(f'({p})', loc='left'); a.set_ylim(-.4, 7.1); a.set_xlabel('current (mA)' if p in 'abcd' else 'frequency (GHz)'); a.set_ylabel('insertion loss (dB)')
h, l = ax[0, 0].get_legend_handles_labels(); h.append(plt.Line2D([], [], color='k', lw=.9)); l.append('formula'); fig.tight_layout(rect=(0, 0, 1, .965)); fig.legend(h, l, loc='upper center', ncol=5, frameon=False, fontsize=8.5); save(fig, 'f9_all24')
