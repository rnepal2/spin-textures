"""Render an energy/charge panel and two saddle views from audited results."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np

from field_gate import MAT


def figure(bulk, edge, output):
    paths = [bulk, edge]
    d = [json.loads(p.with_suffix('.audit.json').read_text()) for p in paths]
    if any(d[0][key] != d[1][key] for key in ("B_T", "nx", "ny", "images")):
        raise ValueError("Figure inputs must share a field, lattice and image count.")
    colors = ['#7f431d', '#176b61']
    labels = ['Interior collapse', 'Edge escape']
    ink, paper = '#122d36', '#fbf8f0'
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'text.color': ink,
                         'xtick.color': ink, 'ytick.color': ink, 'axes.labelcolor': ink})
    fig = plt.figure(figsize=(12, 7.15), facecolor=paper)
    panels = fig.add_gridspec(2, 3, width_ratios=[1, .10, .73], height_ratios=[1.5, 1],
                             left=.092, right=.936, bottom=.12, top=.785, hspace=.12, wspace=.12)
    en = fig.add_subplot(panels[0, 0])
    q = fig.add_subplot(panels[1, 0], sharex=en)
    right = panels[:, 2].subgridspec(2, 1, hspace=.45)
    cards = [fig.add_subplot(right[i, 0]) for i in range(2)]
    fig.text(.092, .934, 'ONE SKYRMION, TWO WAYS TO LOSE IT', size=11, weight='bold', color='#4d6d72')
    barriers = [m['rows'][m['image_climbing']]['E_minus_metastable_meV'] for m in d]
    title = 'Escape costs less than collapse' if barriers[1] < barriers[0] else 'Competing energy barriers'
    fig.text(.092, .865, title, size=28, weight='bold')
    fig.text(.092, .816, f"Same relaxed skyrmion in a strip · {d[0]['B_T']:g} T · "
                        f"{d[0]['nx']} × {d[0]['ny']} triangular lattice", size=12)

    cmap = LinearSegmentedColormap.from_list('mz', ['#4b236f', '#a48bb5', '#fbf9e9'])
    for i, (p, record, color, label) in enumerate(zip(paths,d,colors,labels)):
        rows = record['rows']
        x = np.array([r['path_fraction'] for r in rows])
        energy = np.array([r['E_minus_metastable_meV'] for r in rows])
        charge = np.array([r['Q'] for r in rows])
        k = record['image_climbing']
        en.plot(x, energy, 'o-', lw=1.85, ms=3.4, color=color, label=label)
        en.scatter(x[k], energy[k], color=color, s=45, zorder=7, edgecolor=paper)
        en.annotate(f'{energy[k]:.1f} meV', (x[k], energy[k]), color=color,
                    xytext=(12, 3 if i==0 else -13), textcoords='offset points',
                    fontsize=11, weight='bold')
        if i == 0 and len(record['sampled_geodesic_charge_branch_crossings']) == 1:
            cut = record['sampled_geodesic_charge_branch_crossings'][0]['path_fraction']
            q.plot(np.r_[x[:np.searchsorted(x, cut)], cut, cut, x[np.searchsorted(x, cut):]],
                   np.r_[charge[x<cut], charge[x<cut][-1], charge[x>cut][0], charge[x>cut]],
                   color=color, lw=1.85)
            q.scatter(x, charge, color=color, s=9)
        else:
            q.plot(x, charge, 'o-', lw=1.85, ms=3.4, color=color)

        a = np.load(p.with_suffix('.npz'))['spins'][k]
        yy, xx = np.indices(a.shape[:2], dtype=float)
        yy *= MAT.spacing_nm*np.sqrt(3)/2
        xx = xx*MAT.spacing_nm+yy/np.sqrt(3)
        j, l = np.unravel_index(a[..., 2].argmin(), a.shape[:2])
        X, Y = xx-xx[j,l], yy-yy[j,l]
        ax = cards[i]
        ax.set_facecolor('#e0e8e6')
        # Tile across the periodic seam so a cropped panel never shows a false edge.
        length = a.shape[1]*MAT.spacing_nm
        X = np.concatenate((X-length, X, X+length), axis=1)
        Y = np.tile(Y, (1, 3))
        mz = np.tile(a[..., 2], (1, 3))
        image = ax.tripcolor(X.ravel(), Y.ravel(), mz.ravel(),
                             vmin=-1, vmax=1, cmap=cmap, shading='gouraud')
        if i == 1:
            ax.axhline(Y.min(), color=color, lw=1.1)
            ax.text(2.2, Y.min()-.16, 'open edge', ha='right', va='top', color=color, fontsize=9)
        ax.set(aspect='equal', xlim=(-2.5, 2.5), ylim=(-2.0, 2.0))
        ax.set_title(label + ' at the saddle', loc='left', color=color, fontsize=12, weight='bold', pad=8)
        ax.tick_params(left=False, bottom=False, labelleft=False, labelbottom=False)
        ax.plot([-2.15,-1.15],[1.66,1.66], color=ink, lw=2)
        ax.text(-1.65, 1.48, '1 nm', ha='center', va='top', fontsize=8)
        for spine in ax.spines.values():
            spine.set_visible(False)
    cax = fig.add_axes([.769, .079, .146, .012])
    fig.colorbar(image, cax=cax, orientation='horizontal', ticks=[-1, 0, 1])
    cax.set_title('Out-of-plane spin component', fontsize=8.5, pad=4)
    cax.tick_params(length=0, labelsize=8, pad=2)
    for ax in [en,q]:
        ax.set_facecolor(paper)
        ax.grid(axis='y', color='#dbe1db', lw=.75)
        ax.spines[['top', 'right']].set_visible(False)
        ax.spines[['left', 'bottom']].set_color('#9baca7')
        ax.set_xlim(-.015,1.015)
        ax.tick_params(labelsize=10, length=0, pad=5)
    en.set_ylabel('Energy above starting state (meV)')
    en.set_ylim(min(min(r['E_minus_metastable_meV'] for r in m['rows']) for m in d)-4,
                max(max(r['E_minus_metastable_meV'] for r in m['rows']) for m in d)+19)
    en.tick_params(labelbottom=False)
    en.legend(loc='upper left', frameon=False, borderpad=0, fontsize=9.5)
    q.set_ylabel('Topological charge Q')
    q.set_yticks([-1, -.5, 0])
    q.set_ylim(-1.12, .13)
    q.set_xlabel('Distance along path (normalized; not time)')
    fig.savefig(output, dpi=230, facecolor=paper)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("bulk", type=Path)
    p.add_argument("edge", type=Path)
    p.add_argument("output", type=Path)
    figure(**vars(p.parse_args()))
