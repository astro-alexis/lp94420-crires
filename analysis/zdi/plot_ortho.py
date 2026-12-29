#!/usr/bin/env python3
"""LP 944-20 ZDIpy-UR field map in orthographic projection: the star as seen at i = 55 deg at four rotational phases.

Rows: radial, azimuthal and meridional components; columns: phases 0, 0.25, 0.5 and 0.75. Positive: outwards, in
the direction of rotation (increasing longitude) and towards the visible pole; colour scale and conventions from
plot_polar.py. The star rotates so that features cross the disc from left to right; the cross marks the visible
pole, the bold line the equator and the faint lines latitudes -30, +30 and +60 deg.

The field is evaluated at the centres of a colatitude-longitude grid from runs/<run>/outMagCoeff.dat (ZDIpy's
core/magneticGeom.py) and drawn on the projected grid corners, clipped to the limb. With phase = 1 - longitude/360
deg, the central meridian at phase p is at longitude 360 (1 - p); a point at colatitude c and longitude d from the
central meridian projects to x = sin c sin d, y = sin i cos c - cos i sin c cos d, and is visible if
mu = sin i sin c cos d + cos i cos c > 0.

    python3 plot_ortho.py [runs ...]     # default: quick quick_full -> figures/ortho_<run>.{png,pdf}
    python3 plot_ortho.py --letter       # quick, 0.6 x text width -> ../../paper/figures/lp944_zdipy_ortho.pdf
    python3 plot_ortho.py --letter feh   # the FeH map -> ../../paper/figures/lp944_zdipy_ortho_feh.pdf
"""
import argparse
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Circle

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import core.magneticGeom as MG  # noqa: E402
from plot_polar import BOUNDS, TICKS, TICK_LABELS, CMAP, COMPONENTS, INC  # noqa: E402  (also sets the rcParams: ABC Favorit Edu, 8 pt)

PHASES = (0.0, 0.25, 0.5, 0.75)
LATITUDES = ((0, 0.7, 1.0), (-30, 0.3, 0.5), (30, 0.3, 0.5), (60, 0.3, 0.5))   # latitude, line width, alpha


def field(run, clat, lon):
    h = MG.magSphHarmoicsFromFile(os.path.join(run, 'outMagCoeff.dat'))
    m = MG.magSphHarmoics(h.nl)
    m.alpha, m.beta, m.gamma = h.alpha, h.beta, h.gamma
    m.initMagGeom(np.ravel(clat), np.ravel(lon))
    br, bclat, blon = (x.reshape(np.shape(clat)) for x in m.getAllMagVectors())
    return {'radial': br, 'azimuthal': blon, 'meridional': -bclat}


def project(clat, lon, phase, inc):
    d = lon - 2 * np.pi * (1 - phase)
    x = np.sin(clat) * np.sin(d)
    y = np.sin(inc) * np.cos(clat) - np.cos(inc) * np.sin(clat) * np.cos(d)
    mu = np.sin(inc) * np.sin(clat) * np.cos(d) + np.cos(inc) * np.cos(clat)
    return x, y, mu


def plot(run, out, title=None, letter=False, nclat=180, nlon=360):
    """letter: 0.6 x the A&A text width (side caption), 8 pt, colour bar below; else a larger layout."""
    inc = np.radians(INC)
    clat_e, lon_e = np.linspace(0, np.pi, nclat + 1), np.linspace(0, 2 * np.pi, nlon + 1)
    LONe, CLe = np.meshgrid(lon_e, clat_e)
    LONc, CLc = np.meshgrid(0.5 * (lon_e[1:] + lon_e[:-1]), 0.5 * (clat_e[1:] + clat_e[:-1]))
    comps = field(run, CLc, LONc)
    cmap = ListedColormap(plt.get_cmap(CMAP)(np.linspace(0, 1, len(BOUNDS) - 1)))
    cmap.set_bad('none')                                                # the far side is not drawn
    norm = BoundaryNorm(BOUNDS, ncolors=len(BOUNDS) - 1)
    fig, axes = plt.subplots(len(COMPONENTS), len(PHASES), figsize=(4.25, 3.6) if letter else (6.6, 5.1))
    fs = 8 if letter else 9
    t = np.linspace(0, 2 * np.pi, 361)
    for r, (key, label) in enumerate(COMPONENTS):
        for c, ph in enumerate(PHASES):
            ax = axes[r, c]
            xe, ye, _ = project(CLe, LONe, ph, inc)
            _, _, muc = project(CLc, LONc, ph, inc)
            pcm = ax.pcolormesh(xe, ye, np.ma.masked_where(muc <= 0, comps[key]), cmap=cmap, norm=norm,
                                shading='flat', rasterized=True)
            pcm.set_clip_path(Circle((0, 0), 1, transform=ax.transData))
            ax.plot(np.cos(t), np.sin(t), 'k-', lw=0.6)                # limb
            for lat, lw, alpha in LATITUDES:
                lo = np.linspace(0, 2 * np.pi, 721)
                x, y, mu = project(np.full_like(lo, np.radians(90 - lat)), lo, ph, inc)
                ax.plot(np.where(mu > 0, x, np.nan), np.where(mu > 0, y, np.nan), 'k-', lw=lw, alpha=alpha)
            x, y, _ = project(np.array(0.0), np.array(0.0), ph, inc)
            ax.plot(x, y, 'k+', ms=4 if letter else 5, mew=0.7)         # visible pole
            ax.set_xlim(-1.03, 1.03)
            ax.set_ylim(-1.03, 1.03)
            ax.set_aspect('equal')
            ax.axis('off')
            if r == 0:
                ax.set_title(f'Phase {ph:.2f}', fontsize=fs, pad=3 if letter else 4)
            if c == 0:
                ax.text(-0.1, 0.5, label, transform=ax.transAxes, rotation=90, ha='center', va='center', fontsize=fs)
    if letter:                                                          # colour bar below the 3 x 4 views
        fig.subplots_adjust(left=0.06, right=0.995, bottom=0.17, top=0.93, wspace=0.03, hspace=0.04)
        cax = fig.add_axes([0.28, 0.075, 0.5, 0.025])
        cb = fig.colorbar(pcm, cax=cax, orientation='horizontal', ticks=TICKS)
    else:
        fig.subplots_adjust(left=0.04, right=0.87, bottom=0.01, top=0.95, wspace=0.04, hspace=0.06)
        box = axes[1, -1].get_position()
        cax = fig.add_axes([box.x1 + 0.035, box.y0 - 0.1 * box.height, 0.015, 1.2 * box.height])
        cb = fig.colorbar(pcm, cax=cax, ticks=TICKS)
    cb.set_ticklabels(TICK_LABELS)
    cb.set_label('Magnetic field (kG)')
    if title:
        fig.suptitle(title, fontsize=9, y=1.02)
    for ext in ('pdf',) if letter else ('pdf', 'png'):
        fig.savefig(f'{out}.{ext}', dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f'wrote {out}')


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('runs', nargs='*', default=None, help='runs/<run> (default: quick quick_full feh)')
    ap.add_argument('--letter', action='store_true',
                    help='quick (or the runs given) -> ../../paper/figures/lp944_zdipy_ortho[_<run>].pdf')
    args = ap.parse_args()
    if args.letter:
        for run in args.runs or ['quick']:
            name = 'lp944_zdipy_ortho' + ('' if run == 'quick' else f'_{run}')
            plot(os.path.join(HERE, 'runs', run), os.path.join(HERE, '..', '..', 'paper', 'figures', name), letter=True)
        return
    names = {'quick': 'PotTor', 'quick_full': 'Full', 'feh': 'FeH lines, PotTor'}
    for run in args.runs or ['quick', 'quick_full', 'feh']:
        plot(os.path.join(HERE, 'runs', run), os.path.join(HERE, 'figures', f'ortho_{run}'),
             title=f'LP 944-20, ZDIpy-UR, {names.get(run, run)} (runs/{run}), i = {INC:g}°')


if __name__ == '__main__':
    main()
