#!/usr/bin/env python3
"""LP 944-20 ZDIpy-UR field maps in Hammer projection, with ZDIpy's own plotter (utils/plotMagHammer.py, unchanged).

For each run: radial, azimuthal and meridional maps on one symmetric scale (ZDIpy's choice: the largest |B| of the
three); latitudes below -i grey; the observed phases ticked below the visibility limit; phase increases to the right
(longitude = 360 deg x (1 - phase)). plotHammerPhaseLat reads ./outLineModels.dat for the phases, hence the chdir,
and ends with plt.show(), which does nothing with the Agg backend; the figure is then saved.

    python3 plot_hammer.py [runs ...]        # default: quick quick_full -> figures/hammer_<run>.{png,pdf}
    python3 plot_hammer.py --letter          # quick, ABC Favorit Edu, no title -> ../../paper/figures/lp944_zdipy_hammer.pdf
"""
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import core.magneticGeom as MG  # noqa: E402
import utils.plotMagHammer as PMH  # noqa: E402

INC = 55.0
NCLAT = 90
TITLES = {'quick': 'PotTor', 'quick_full': 'Full'}


def letter():
    """Appendix B figure of the letter: the PotTor run, in the font of the other letter figures, without title."""
    plt.rcParams.update({'font.family': 'ABC Favorit Edu', 'mathtext.fontset': 'custom', 'mathtext.rm': 'ABC Favorit Edu',
                         'pdf.fonttype': 42})
    out = os.path.join(HERE, '..', '..', 'paper', 'figures', 'lp944_zdipy_hammer.pdf')
    os.chdir(os.path.join(HERE, 'runs', 'quick'))
    PMH.plotHammerPhaseLat(MG.magSphHarmoicsFromFile('outMagCoeff.dat'), NCLAT, INC)
    plt.gcf().savefig(out, bbox_inches='tight')
    plt.close('all')
    print(f'wrote {out}')


def main():
    plt.rcParams['pdf.fonttype'] = 42
    if sys.argv[1:] == ['--letter']:
        return letter()
    out = os.path.join(HERE, 'figures')
    os.makedirs(out, exist_ok=True)
    for run in sys.argv[1:] or ['quick', 'quick_full']:
        os.chdir(os.path.join(HERE, 'runs', run))
        PMH.plotHammerPhaseLat(MG.magSphHarmoicsFromFile('outMagCoeff.dat'), NCLAT, INC)
        fig = plt.gcf()
        fig.suptitle(f'LP 944-20, ZDIpy-UR, {TITLES.get(run, run)} (runs/{run}), i = {INC:g}°', fontsize=10, y=1.02)
        for ext in ('png', 'pdf'):
            fig.savefig(os.path.join(out, f'hammer_{run}.{ext}'), dpi=200, bbox_inches='tight')
        plt.close(fig)
        print(f'wrote {out}/hammer_{run}.png/.pdf')


if __name__ == '__main__':
    main()
