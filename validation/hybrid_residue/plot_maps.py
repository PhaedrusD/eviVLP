#!/usr/bin/env python3
"""plot_maps.py - phi/psi maps of the blocked dipeptides (results/*.npz).

Rows: Lys, Cys, Tyr. Columns: CHARMM36m; the residue written by EVI; EVI minus
CHARMM36m; the same difference when the backbone atoms keep CGenFF's charges.
Energies are relative to the lowest point of each map (kcal/mol).

usage: python3 plot_maps.py [results dir]
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

res = Path(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).parent / 'results')
plt.rcParams.update({'font.family': 'sans-serif',
                     'font.sans-serif': ['Liberation Sans', 'Arial', 'DejaVu Sans'],
                     'font.size': 8, 'axes.linewidth': 0.6, 'pdf.fonttype': 42})
INK, MUTED = '#222222', '#6b6b6b'
EMAX, DMAX = 12.0, 3.0
seq = plt.get_cmap('Blues_r')                       # one hue: dark = low energy
div = LinearSegmentedColormap.from_list(
    'div', ['#1f5fa8', '#8fb4dc', '#efefef', '#e3a27f', '#b5402b'])
edges = np.arange(-187.5, 180, 15)
rows = [('lys', 'Lysine'), ('cys', 'Cysteine'), ('tyr', 'Tyrosine')]
cols = ['CHARMM36m', 'Residue written by EVI', 'EVI − CHARMM36m',
        'CGenFF backbone charges\n− CHARMM36m']

fig = plt.figure(figsize=(7.0, 6.0))
gs = fig.add_gridspec(4, 4, height_ratios=[1, 1, 1, 0.055], hspace=0.16, wspace=0.10,
                      left=0.105, right=0.985, top=0.93, bottom=0.115)
for r, (aa, label) in enumerate(rows):
    z = np.load(res / f'{aa}_maps.npz')
    rep = json.load(open(res / f'{aa}_report.json'))
    rel = {k: z[k] - z[k].min() for k in ('c36', 'evi', 'cgq')}
    panels = [rel['c36'], rel['evi'], rel['evi'] - rel['c36'], rel['cgq'] - rel['c36']]
    for c, data in enumerate(panels):
        ax = fig.add_subplot(gs[r, c])
        if c < 2:
            im_seq = ax.pcolormesh(edges, edges, data.T, cmap=seq, vmin=0, vmax=EMAX,
                                   rasterized=True)
            ax.contour(np.arange(-180, 180, 15), np.arange(-180, 180, 15), data.T,
                       levels=[2, 4, 6, 8, 10], colors='white', linewidths=0.35, alpha=0.7)
        else:
            im_div = ax.pcolormesh(edges, edges, data.T, cmap=div, vmin=-DMAX, vmax=DMAX,
                                   rasterized=True)
            m = rep['map']['evi' if c == 2 else 'cgq']
            ax.text(0.03, 0.04, f"RMS {m['relaxed_rms_within_5']:.2f}, "
                    f"largest {m['relaxed_max_abs_within_5']:.2f}",
                    transform=ax.transAxes, fontsize=6.5, color=INK,
                    bbox=dict(facecolor='white', edgecolor='none', alpha=0.85, pad=1.5))
        ax.set_xlim(-187.5, 172.5)
        ax.set_ylim(-187.5, 172.5)
        ax.set_xticks([-180, -90, 0, 90])
        ax.set_yticks([-180, -90, 0, 90])
        ax.set_aspect('equal')
        ax.tick_params(length=2.5, width=0.5, colors=MUTED, labelcolor=INK, labelsize=7)
        for s in ax.spines.values():
            s.set_color(MUTED)
        if r < 2:
            ax.set_xticklabels([])
        else:
            ax.set_xlabel('φ (degrees)', labelpad=2)
        if c > 0:
            ax.set_yticklabels([])
        else:
            ax.set_ylabel(f'{label}\nψ (degrees)', labelpad=2)
        if r == 0:
            ax.set_title(cols[c], fontsize=8, color=INK, pad=5)

cax = fig.add_subplot(gs[3, 0:2])
cb = fig.colorbar(im_seq, cax=cax, orientation='horizontal', extend='max')
cb.set_label('Energy above the lowest point of the map (kcal/mol)', labelpad=2)
cax2 = fig.add_subplot(gs[3, 2:4])
cb2 = fig.colorbar(im_div, cax=cax2, orientation='horizontal', extend='both')
cb2.set_label('Difference in relative energy (kcal/mol)', labelpad=2)
for b in (cb, cb2):
    b.outline.set_linewidth(0.5)
    b.outline.set_edgecolor(MUTED)
    b.ax.tick_params(length=2.5, width=0.5, colors=MUTED, labelcolor=INK, labelsize=7)
for cx in (cax, cax2):                 # shorter bars, moved down clear of the x labels
    p = cx.get_position()
    cx.set_position([p.x0 + 0.06, p.y0 - 0.035, p.width - 0.12, p.height])

for ext, kw in (('png', dict(dpi=600)), ('pdf', dict(dpi=600)), ('tif', dict(dpi=600,
                pil_kwargs={'compression': 'tiff_lzw'}))):
    fig.savefig(res / f'phi_psi_maps.{ext}', **kw)
print('wrote', res / 'phi_psi_maps.png')
