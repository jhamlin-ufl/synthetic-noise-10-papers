"""c_<paper>.pdf: the affected panel of the published figure beside the curves read from it, in the same page coordinates."""
import sys; sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parents[1]))
from common import *
from PIL import Image
from panels import P

COLOR = {(q['folder'], q['file']): q['color'] for q in csv.DictReader(open(DATA / 'curve_index.csv'))}
for key, (folder, figure, B, frames, stacked, ms) in P.items():
    w, h = B[2] - B[0], B[3] - B[1]
    fig, ax = plt.subplots(2, 1, figsize=(FW * .86, 2 * FW * .86 * h / w + .5)) if stacked else plt.subplots(1, 2, figsize=(FW, FW / 2 * h / w + .3))
    ax[0].imshow(Image.open(DATA / 'published_panels' / f'{key}.png'), extent=(B[0], B[2], B[1], B[3]), aspect='equal', interpolation='lanczos')
    for x0, y0, x1, y1, xt, yt, *right in frames:
        ax[1].add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fill=False, ec='k', lw=.7, zorder=9))
        for p, v in xt.items(): ax[1].plot([p, p], [y0, y0 + .015 * h], 'k-', lw=.6, zorder=9); ax[1].text(p, y0 - .012 * h, str(v).replace('-', '−'), ha='center', va='top', fontsize=7)
        left = x0 - B[0] > .06 * w
        for p, v in yt.items(): ax[1].plot([x0, x0 + .012 * w], [p, p], 'k-', lw=.6, zorder=9); ax[1].text(x0 - .012 * w if left else x0 + .02 * w, p, str(v).replace('-', '−'), ha='right' if left else 'left', va='center', fontsize=7, zorder=10)
        for p, v in (right[0] if right else {}).items(): ax[1].plot([x1 - .012 * w, x1], [p, p], 'k-', lw=.6, zorder=9); ax[1].text(x1 + .012 * w, p, v, ha='left', va='center', fontsize=7)
    for f in sorted((DATA / 'papers' / folder).glob(f'{figure}_[lm]*_[0-9][0-9][0-9].csv')):
        if key == 'pss2018' and not 16 <= int(f.stem[-3:]) <= 23: continue          # panel (c) only
        x, y = read_points(f'{folder}/{f.name}'); line = '_line_' in f.name
        inside = [(x > a[0] - 2) & (x < a[2] + 2) & (y > a[1] - 2) & (y < a[3] + 2) for a in frames]
        if max(i.sum() for i in inside) < (.25 * len(x) if key == 'pss2018' else .6 * len(x) if line else 12): continue
        m = np.any(inside, axis=0); ax[1].plot(x[m], y[m], '-' if line else 'o', lw=.6, ms=ms * (.6 if stacked else .7), mew=0, color=COLOR[folder, f.name])
    for a in ax:
        a.set_xlim(B[0], B[2]); a.set_ylim(B[1], B[3]); a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([]); [s.set_visible(False) for s in a.spines.values()]
    ax[0].set_title('(a) published figure (detail)', loc='left'); ax[1].set_title('(b) curves read from the figure', loc='left'); fig.tight_layout(w_pad=.4, h_pad=.5); save(fig, f'c_{key}')
