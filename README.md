# LP 944-20: a large-scale magnetic field from CRIRES+ spectropolarimetry

Analysis and letter for the detection of circular polarisation in the atomic lines of the brown dwarf
LP 944-20. The data are the ten public Stokes V sequences of ESO programme 116.2918 (CRIRES+, J1228, 0.4" slit),
taken on five nights from 2025-11-23 to 2025-12-03.

## Layout

| Path | Contents |
|---|---|
| `data/reduced/` | the ten sequences, reduced with CRIRES-POL-MF (cr2res 2.0.0): `cr2res_obs_pol_demodulated.fits` (I, V/I and N/I per nod), `rawhdr/` (headers of the eight raw frames), pipeline logs and SOF |
| `data/vipere/` | telluric fits per sequence and nod: `tell_{A,B}.fits` (model and corrected I), `qc_{A,B}.txt` and `qc_summary.txt` (QC per segment), vipere's own inputs, outputs and logs |
| `analysis/lsd/` | telluric correction, LSD, longitudinal field, rotation phases: scripts, VALD list (`t2500g4.5.sel`), SkyCalc cache (`telluric/`) and the LSD run |
| `analysis/zdi/` | Zeeman-Doppler imaging with ZDIpy-UR: code, set-up, runs and results, see `analysis/zdi/README.md` |
| `paper/` | the letter (A&A): `lp944-20_letter.tex` (Observations, LSD and Results written; the abstract, Introduction, Discussion and both appendices are empty headings), bibliography, tables, `figures/` with `make_figures.py` and `make_telluric_figure.py`, `compile.sh`; `notes/` has the ESO archive survey and the target properties |

`analysis/lsd/LP944-20_vipere/` is the LSD of the letter: Stokes I divided by the vipere telluric model, mask of
105 lines without H, He, Na, K and Ca, 3 km/s velocity steps without regularisation (`lsd_bd.py`'s defaults for
LP 944-20). It holds the profiles of each polarimetric sequence (nod) and nodding cycle, `summary.txt` (B_l, N_l and
FAP) and the rotation phases (`phase/`).

## Running

The scripts find the data and the other folders from their own location, but relative arguments such as `--out`
and `--sel` are read from the current folder: run the commands below from the folders they `cd` to. In order:

```sh
cd analysis/lsd
uv run tell_vipere.py LP_944-20_J1228_20251123T004322_s0 ...   # vipere fit per sequence and nod -> data/vipere/
uv run qc_vipere.py                                            # QC per segment -> data/vipere/*/qc_{A,B}.txt, qc_summary.txt
uv run lsd_bd.py --target LP944-20 --vipere                    # LSD -> LP944-20_vipere/summary.txt (B_l, N_l, FAP)
uv run phase_lp944.py                                          # -> LP944-20_vipere/phase/
cd ../zdi                                                      # ZDIpy-UR, see README.md here
python3 setup_lp944.py                                         # data/*.lsd, config_lp944.yaml, config_mean.yaml
python3 zdipy.py --config config_lp944.yaml --outdir runs/quick
python3 plot_hammer.py --letter                                # Hammer map -> paper/figures/lp944_zdipy_hammer.pdf
python3 plot_stokesV_zdipy.py runs/quick --letter              # observed and model profiles -> paper/figures/lp944_zdipy_fits.pdf
cd ../../paper/figures && uv run make_figures.py               # LSD figure (mean), tab_sets.tex, numbers.txt
uv run make_telluric_figure.py                                 # I before and after vipere -> lp944_telluric.pdf
cd .. && ./compile.sh
```

External tools: [uv](https://docs.astral.sh/uv/) (the LSD scripts declare numpy, scipy, astropy and matplotlib
inline); `pylsd` (pyLSD, `~/research/pyLSD`, installed as a uv tool); `vipere` (`~/research/vipere`, branch
uppsala), for `tell_vipere.py` only; Python 3 with numpy, scipy, pyyaml, joblib, astropy and matplotlib for ZDIpy-UR.
`lsd_bd.py` queries the ESO SkyCalc API only for an airmass and water vapour pair that is not in
`analysis/lsd/telluric/`. The figures use the Roboto, FreeSans and Source Sans 3 fonts.

## Origin

This folder was assembled on 2026-12-16 from `~/playzone/bd`, which is unchanged and also holds the work on
SIMP J0136+0933 and LSR J1835+3259. The scripts there were adapted to this layout by changing their paths, and the
ZDIpy-UR scripts no longer import zdipot's files (one helper module, `lsd_profiles.py`, replaces them). Everything
but the vipere fits themselves was re-run from this layout: the vipere QC, the LSD, the phases, the letter's table
and figures, and the ZDIpy-UR set-up, calibration and map. The outputs are identical to the copied ones and the
letter figures pixel-identical, except `numbers.txt`, which no longer lists the check runs or the single species
below, and two ZDIpy-UR plots without zdipot (`analysis/zdi/figures/stokesIV_quick.*`,
`analysis/zdi/calib/calibration.png`).

On 2026-12-16 the LSD was rerun with 3 km/s steps and no regularisation instead of the 1.8 km/s Tikhonov-regularised
profiles copied from `~/playzone/bd` (R ~ 50 000 with the 0.4" slit; the regularised bins were correlated, so the
FAPs were too conservative and the first-moment errors 1.8x too small: B_l +265 +- 13 G became +268 +- 24 G). The
phases' B_l fits, the letter's Table 1, figures and numbers, and the ZDIpy-UR inputs, calibration and maps were all
redone from it (`analysis/lsd/lsd_bd.py` and `analysis/zdi/README.md` give the details).

Left in `~/playzone/bd`:

- the LSD checks quoted in Sect. 4 of the letter: the SkyCalc mask (B_l = +417 G), the full spectrum (+264 G) and
  the mask with K I and Ca I (+264 G), in `lsd/LP944-20{,_full,_withK}/`. `lsd_bd.py` can still redo them
  (`--target LP944-20` without `--vipere`, `--full`, `--exclude H,He`), but `numbers.txt` no longer lists them;
- the Landé split quoted in Sect. 4 (`lande_split.py`, `lsd/LP944-20_vipere/lande/`) and the LSD of single species,
  formerly Appendix A of the letter (`lsd_species.py`, `lsd/LP944-20_vipere/species/`,
  `letter/figures/lp944_lsd_species.pdf`, `letter/tab_species.tex`);
- the check of the sign of V in Sect. 4: V DO Eri, the polarised standard (`polmf/reduced/2025-11-25/V_DO_Eri_*`,
  `lsd/DOEri/`, `t3000g4.5.sel`), and the cr2res 1.4.2 reductions of the two 2025-11-26 sequences;
- zdipot (`zdi/`), the code of the first ZDI map, and that map's two figures for the letter
  (`letter/figures/lp944_zdi_{map,fits}.*`);
- files that no script reads or that the scripts regenerate: the per-exposure extractions, trace tables and
  cr2res's own polarimetric products (`cr2res_obs_pol_{extracted,tw}*.fits`, `cr2res_obs_pol_pol_spec{A,B}.fits`,
  about 31 MB per sequence), vipere's plots per order (96 MB), and the pyLSD model spectra (`*.mod`);
- the CRIRES-POL-MF working folder of the cr2res 1.4.2 reductions (`polmf/`: calibrations, raw frames, database).
