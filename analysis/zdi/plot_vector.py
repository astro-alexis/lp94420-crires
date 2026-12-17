#!/usr/bin/env python3
"""LP 944-20 ZDIpy-UR field map as a vector field: the star as seen at i = 55 deg at four rotational phases.

In the style of O. Kochukhov's spherical plots of the field vector: arrows on a uniform disc, of length proportional
to the field strength (1 kG = 0.25 stellar radius), red where the field points out of the star (B_r > 0) and blue
where it points in. An outward arrow starts at the surface and an inward one ends there (as ZDIpy's
utils/plotMag3D.py does), so that every arrow lies outside the star: the arrows of the visible hemisphere are drawn
on the disc, back to front, and those of the far side only where they stick out beyond the limb. Phases, projection
and field components are those of plot_ortho.py; the line is the equator.

The arrows sit at the cell centres of a ZDIpy stellar grid of NRINGS colatitude rings (core/geometryStellar.py; the
runs use 52). At colatitude c and longitude d from the central meridian, the unit vectors along r, colatitude and
longitude are (sin c sin d, sin c cos d, cos c), (cos c sin d, cos c cos d, -sin c) and (cos d, -sin d, 0) in the
frame of plot_ortho.py's projection (e1 to the right, e2 towards the observer in the equatorial plane, e3 along the
rotation axis); on the sky, x = e1, y = sin i e3 - cos i e2 (up) and z = sin i e2 + cos i e3 (towards the observer).

    python3 plot_vector.py [runs ...]     # default: quick quick_full -> figures/vector_<run>.{png,pdf}
"""
import argparse
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.path import Path

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import core.geometryStellar as GS  # noqa: E402
from plot_ortho import PHASES, field, project  # noqa: E402
from plot_polar import INC  # noqa: E402  (also sets the rcParams: ABC Favorit Edu, 8 pt)

plt.rcParams['pdf.fonttype'] = 42                       # TrueType in the PDF, not Type 3

NRINGS = 30
SCALE = 0.25 / 1000                                     # stellar radii per G: 1 kG = 0.25 R
SURFACE, OUT, IN = '#ffd09f', '#9f1d20', '#005a8d'      # sampled from Kochukhov's figure
ARROW = dict(angles='xy', scale_units='xy', scale=1, units='inches', width=0.4 / 72, headwidth=3,
             headlength=3.5, headaxislength=3)


def sky(clat, lon, br, bclat, blon, phase, inc):
    """Field vector on the sky: x to the right, y up, z towards the observer."""
    d = lon - 2 * np.pi * (1 - phase)
    sc, cc, sd, cd = np.sin(clat), np.cos(clat), np.sin(d), np.cos(d)
    b1 = br * sc * sd + bclat * cc * sd + blon * cd
    b2 = br * sc * cd + bclat * cc * cd - blon * sd
    b3 = br * cc - bclat * sc
    return b1, np.sin(inc) * b3 - np.cos(inc) * b2, np.sin(inc) * b2 + np.cos(inc) * b3


def outside_disc():
    """Clip path for the far side: everything but the disc (a square with a hole wound the other way)."""
    t = np.linspace(2 * np.pi, 0, 361)
    verts = [(-3, -3), (3, -3), (3, 3), (-3, 3), (-3, -3)] + list(zip(np.cos(t), np.sin(t)))
    codes = [Path.MOVETO] + 3 * [Path.LINETO] + [Path.CLOSEPOLY] + [Path.MOVETO] + 359 * [Path.LINETO] + [Path.CLOSEPOLY]
    return Path(verts, codes)


def arrows(ax, x0, y0, u, v, inward, sel, depth, **kw):
    """Quiver of the selected arrows, from the back to the front."""
    k = np.flatnonzero(sel)[np.argsort(depth[sel])]
    return ax.quiver(x0[k], y0[k], u[k], v[k], color=[IN if i else OUT for i in inward[k]], **ARROW, **kw)


def plot(run, out, title=None, nrings=NRINGS):
    inc = np.radians(INC)
    g = GS.starGrid(nrings, verbose=0)
    b = field(run, g.clat, g.long)
    br, bclat, blon = b['radial'], -b['meridional'], b['azimuthal']
    inward = br < 0
    lim = max(1.25, 1.03 + SCALE * np.max(np.sqrt(br**2 + bclat**2 + blon**2)))
    fig, axes = plt.subplots(1, len(PHASES), figsize=(6.6, 1.95))
    lo = np.linspace(0, 2 * np.pi, 721)
    for ax, ph in zip(axes, PHASES):
        x, y, z = project(g.clat, g.long, ph, inc)
        u, v, w = (SCALE * c for c in sky(g.clat, g.long, br, bclat, blon, ph, inc))
        x0, y0 = x - inward * u, y - inward * v                 # the tail: off the surface for an inward arrow
        depth = z + (0.5 - inward) * w                          # of the arrow's middle
        out_disc = (x0**2 + y0**2 > 1) | ((x0 + u)**2 + (y0 + v)**2 > 1)
        far = arrows(ax, x0, y0, u, v, inward, (z < 0) & out_disc, depth, zorder=1)
        far.set_clip_path(outside_disc(), ax.transData)
        ax.add_patch(Circle((0, 0), 1, fc=SURFACE, ec='none', zorder=2))
        ex, ey, ez = project(np.full_like(lo, np.pi / 2), lo, ph, inc)
        ax.plot(np.where(ez > 0, ex, np.nan), np.where(ez > 0, ey, np.nan), 'k-', lw=0.5, alpha=0.4, zorder=2.5)
        near = arrows(ax, x0, y0, u, v, inward, z >= 0, depth, zorder=3)
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        ax.set_aspect('equal')
        ax.axis('off')
        ax.set_title(f'Phase {ph:.2f}', fontsize=9, pad=0)
    fig.subplots_adjust(left=0.0, right=0.86, bottom=0.0, top=0.9, wspace=0.0)
    for y, color, label in ((0.6, OUT, 'Outward'), (0.4, IN, 'Inward')):   # 1 kG arrows, tip at x = 1.2
        ax.quiverkey(near, 1.2, y, SCALE * 1000, '', coordinates='axes', labelpos='E', color=color)
        ax.text(1.23, y, label, transform=ax.transAxes, va='center')       # (QuiverKey labels escape the tight bbox)
    ax.text(1.2 - SCALE * 1000 / (4 * lim), 0.75, '1 kG', transform=ax.transAxes, ha='center', va='center')
    if title:
        fig.suptitle(title, fontsize=9, y=1.06)
    for ext in ('pdf', 'png'):
        fig.savefig(f'{out}.{ext}', dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f'wrote {out}')


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('runs', nargs='*', default=['quick', 'quick_full'])
    args = ap.parse_args()
    names = {'quick': 'PotTor', 'quick_full': 'Full'}
    for run in args.runs:
        plot(os.path.join(HERE, 'runs', run), os.path.join(HERE, 'figures', f'vector_{run}'),
             title=f'LP 944-20, ZDIpy-UR, {names.get(run, run)} (runs/{run}), i = {INC:g}°')


if __name__ == '__main__':
    main()
