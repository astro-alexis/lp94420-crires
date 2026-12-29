#!/usr/bin/env python3
"""LP 944-20 ZDIpy-UR field maps in flattened polar projection, in the style of the RU Lup paper
(~/research/RULup/analysis/zdi/plot_maps.py, map_polar_magnetic.pdf).

Radial, azimuthal and meridional components, each seen from the visible rotational pole (centre) out to the lowest
latitude in view (-i, dashed rim), on one discrete colour scale. Positive: outwards, counterclockwise (seen from the
pole, the direction of increasing longitude and of rotation) and towards the visible pole. The bold circle is the
equator, the faint ones latitudes +30 and +60 deg; ticks inside the rim mark rotational phase every 0.05, ticks
outside it the phases of the observations (runs/<run>/outLineModels.dat).

The field is evaluated on a regular grid from the spherical-harmonic coefficients (runs/<run>/outMagCoeff.dat) with
ZDIpy's core/magneticGeom.py, as utils/plotMagHammer.py does (which checks against comp-ana.py: mean |B| 544.0 G,
max |B| 810.5 G for runs/quick). Phase = 1 - longitude / 360 deg (ZDIpy's convention), so that in the polar axes
(phase 0 at the bottom, increasing clockwise) the angle is the longitude counterclockwise from the bottom.

    python3 plot_polar.py [runs ...]     # default: quick quick_full -> figures/polar_<run>.{png,pdf}

The letter shows the map in orthographic projection instead (plot_ortho.py, which takes its colour scale from here).
One colour scale for all maps (atomic and FeH), so that their strengths compare directly: ColorBrewer RdBu, bins of
250 G centred on multiples of 250 G (white for |B| < 125 G), up to +-1875 G, which covers the strongest map (FeH,
1.74 kG). Until 2026-12-29 it was the RU Lup paper's (bwr, +-1 kG in uneven bins).
"""
import argparse
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
import matplotlib.patheffects as pe

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import core.magneticGeom as MG  # noqa: E402

INC = 55.0                                          # deg, as the runs
BOUNDS = list(np.arange(-1875, 1876, 250))           # G: 15 bins of 250 G, the middle one white
TICKS = [-1500, -1000, -500, 0, 500, 1000, 1500]
TICK_LABELS = [f'{t / 1000:g}'.replace('-', '\u2212') for t in TICKS]   # in kG: short enough for the letter's bar
CMAP = 'RdBu_r'                                      # ColorBrewer, diverging, near-white middle
COMPONENTS = (('radial', 'Radial field'), ('azimuthal', 'Azimuthal field'), ('meridional', 'Meridional field'))
LAT_CIRCLES = (30, 60)                              # colatitudes (deg) of the faint circles: latitudes +60, +30
TICK_COLOR = '#323232'

plt.rcParams.update({'font.family': 'ABC Favorit Edu', 'mathtext.fontset': 'custom', 'mathtext.rm': 'ABC Favorit Edu',
                     'mathtext.it': 'ABC Favorit Edu:italic', 'font.size': 8, 'pdf.fonttype': 42})


def field(run, nclat=181, nlon=361):
    """Colatitude and longitude (rad) and the three components (G) on a regular grid."""
    h = MG.magSphHarmoicsFromFile(os.path.join(run, 'outMagCoeff.dat'))
    clat = np.linspace(1e-5, np.pi - 1e-5, nclat)
    lon = np.linspace(0.0, 2 * np.pi, nlon)
    m = MG.magSphHarmoics(h.nl)
    m.alpha, m.beta, m.gamma = h.alpha, h.beta, h.gamma
    m.initMagGeom(np.repeat(clat, nlon), np.tile(lon, nclat))
    br, bclat, blon = (x.reshape(nclat, nlon) for x in m.getAllMagVectors())
    return clat, lon, {'radial': br, 'azimuthal': blon, 'meridional': -bclat}


def obs_phases(run):
    return np.array([float(l.split()[1]) for l in open(os.path.join(run, 'outLineModels.dat'))
                     if l.startswith('#cycle')]) % 1.0


def setup(ax, vis, phases):
    th = np.linspace(0, 2 * np.pi, 361)
    ax.plot(th, np.full_like(th, 90.0), 'k-', lw=0.7)                     # equator
    for c in LAT_CIRCLES:
        ax.plot(th, np.full_like(th, c), 'k-', lw=0.3, alpha=0.5)
    ax.plot(th, np.full_like(th, vis), 'k--', lw=0.7)                     # lowest latitude in view
    halo = [pe.withStroke(linewidth=1.8, foreground='white')]             # visible on dark and light fields
    for k in range(20):                                                   # phase every 0.05, inside the rim
        t = -2 * np.pi * k * 0.05
        ax.plot([t, t], [vis - 9, vis], color=TICK_COLOR, lw=0.7, zorder=4, path_effects=halo)
    for p in phases:                                                      # observed phases, outside the rim
        t = -2 * np.pi * p
        ax.plot([t, t], [vis + 4, vis + 10], color=TICK_COLOR, lw=0.6, clip_on=False, zorder=5)
    ax.set_rlim(0, vis)
    ax.set_theta_zero_location('S')
    ax.set_theta_direction(1)
    ax.set_yticks([])                                                     # latitude circles: see the caption
    ax.spines['polar'].set_visible(False)                                 # so that the dashed rim shows
    ax.set_thetagrids([0, 90, 180, 270], labels=['0', '0.75', '0.5', '0.25'])
    ax.tick_params(axis='x', length=0, pad=6)
    ax.grid(False)


def plot(run, out, title=None):
    clat, lon, comps = field(run)
    phases = obs_phases(run)
    vis = 90.0 + INC
    cmap = ListedColormap(plt.get_cmap(CMAP)(np.linspace(0, 1, len(BOUNDS) - 1)))
    norm = BoundaryNorm(BOUNDS, ncolors=len(BOUNDS) - 1)
    fig = plt.figure(figsize=(6.9, 2.5))
    gs = fig.add_gridspec(1, 3, wspace=0.55, left=0.03, right=0.88, top=0.84, bottom=0.06)
    for k, (key, label) in enumerate(COMPONENTS):
        ax = fig.add_subplot(gs[0, k], projection='polar')
        pcm = ax.pcolormesh(lon, np.degrees(clat), comps[key], cmap=cmap, norm=norm, shading='nearest',
                            rasterized=True)
        setup(ax, vis, phases)
        ax.set_title(label, fontsize=9, pad=14)
    box = ax.get_position()                                               # the colour bar next to the last map
    cax = fig.add_axes([box.x1 + 0.07, box.y0 + 0.15 * box.height, 0.012, 0.7 * box.height])
    cb = fig.colorbar(pcm, cax=cax, ticks=TICKS, spacing='proportional')
    cb.set_ticklabels(TICK_LABELS)
    cb.set_label('Magnetic field (kG)')
    if title:
        fig.suptitle(title, fontsize=9, y=1.04)
    for ext in ('pdf', 'png'):
        fig.savefig(f'{out}.{ext}', dpi=200, bbox_inches='tight')
    plt.close(fig)
    print(f'wrote {out}')


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('runs', nargs='*', default=['quick', 'quick_full', 'feh'])
    args = ap.parse_args()
    names = {'quick': 'PotTor', 'quick_full': 'Full', 'feh': 'FeH lines, PotTor'}
    for run in args.runs:
        plot(os.path.join(HERE, 'runs', run), os.path.join(HERE, 'figures', f'polar_{run}'),
             title=f'LP 944-20, ZDIpy-UR, {names.get(run, run)} (runs/{run}), i = {INC:g}°')


if __name__ == '__main__':
    main()
