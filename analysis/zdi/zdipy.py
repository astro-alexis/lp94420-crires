#!/usr/bin/python3
"""
ZDIpy - Zeeman Doppler Imaging with Python

Generate synthetic line profiles in Stokes I and V using spherical harmonic
expansion of magnetic fields and Maximum Entropy Method reconstruction.

Supports two line profile calculation modes:
    - 'UR': Full Unno-Rachkovsky solution with Milne-Eddington atmosphere (default, more accurate)
    - 'Voigt': Weak field approximation with Voigt profiles (faster)
"""

__version__ = "0.5.0"

import numpy as np
import core.mainFuncs as mf
import core.readObs as readObs
import core.geometryStellar as geometryStellar
import core.magneticGeom as magneticGeom
import core.brightnessGeom as brightnessGeom
import core.memSimple3 as memSimple


def main(par=None, obsSet=None, lineData=None, verbose=1, lineMode='UR', num='', outdir='',
         line_strength=None, gauss_width=None, lorentz_width=None, ffi=None, ffv=None,
         wavelength=None, lande_g=None, limb_darkening=None, gravity_darkening=None, beta=None):
    """
    Main ZDI inversion program.

    Performs Zeeman Doppler Imaging to reconstruct stellar surface brightness
    and magnetic field maps from spectropolarimetric observations.

    Args:
        par (readParamsZDI, optional): Parameter object. If None, reads from inzdi.dat
        obsSet (list, optional): List of observation objects. If None, reads from files
        lineData (lineData, optional): Line parameter object. If None, reads from model file
        verbose (int): Verbosity level (0=quiet, 1=normal, 2=debug)
        lineMode (str): Line profile mode - 'UR' (default, Unno-Rachkovsky) or 'Voigt'
        num (str): Suffix for output files (useful for parameter sweeps)
        outdir (str): Output directory for all result files (default: current directory)

    Returns:
        tuple: (iIter, entropy, chi2, test, meanBright, meanBrightDiff, meanMag)
            - iIter: Number of iterations performed
            - entropy: Final entropy value
            - chi2: Final chi-squared value
            - test: Final test statistic
            - meanBright: Mean brightness
            - meanBrightDiff: Mean brightness variation
            - meanMag: Mean magnetic field strength

    Line Profile Modes:
        UR mode (Unno-Rachkovsky) - DEFAULT:
            - Full polarized radiative transfer solution
            - Slower computation (numerical derivatives)
            - Accurate for all magnetic field strengths
            - Supports magnetic area filling factors
            - Requires model-ur-line.dat (10 parameters)

        Voigt mode:
            - Uses weak field Zeeman approximation
            - Faster computation
            - Good for weak to moderate magnetic fields (<1-2 kG)
            - Requires model-voigt-line.dat (7 parameters)
    """
    import os

    # Create output directory if specified and doesn't exist
    if outdir:
        os.makedirs(outdir, exist_ok=True)

    # Helper function to construct output file paths
    def outpath(filename):
        """Prepend output directory to filename if specified."""
        return os.path.join(outdir, filename) if outdir else filename

    # Import appropriate line profile module based on mode
    if lineMode == 'UR':
        import core.lineprofileUnnoR as lineprofile
    elif lineMode == 'Voigt':
        import core.lineprofileVoigt as lineprofile
    else:
        raise ValueError(f"Unknown lineMode '{lineMode}'. Must be 'Voigt' or 'UR'.")
    
    ###############################
    #Read in model and observation details
    
    #read file of model/control parameters
    if par is None:
        par = mf.readParamsZDI('inzdi.dat')
    # read in the observed spectra/LSD profiles
    if obsSet is None :
        obsSet = readObs.obsProfSetInRange(par.fnames, par.velStart,
                                           par.velEnd, par.velRs)
    par.setTarget()
    par.setCalcdIdV(verbose)
    par.calcCycles(verbose)
    
    #Get the model line data, for use in diskIntProf (and localProfile)
    if lineData is None:
        # Check if line profile is defined in YAML config
        if hasattr(par, 'lineProfile') and par.lineProfile is not None:
            lineData = lineprofile.lineData(par.lineProfile, par.instrumentRes)
        else:
            # Fall back to legacy file format
            if lineMode == 'UR':
                lineDataFile = 'model-ur-line.dat'
            else:
                lineDataFile = 'model-voigt-line.dat'
            lineData = lineprofile.lineData(lineDataFile, par.instrumentRes)

    # Apply command-line overrides to line profile parameters
    if line_strength is not None:
        lineData.str[0] = line_strength
        if verbose >= 1:
            print(f'Line strength overridden to: {line_strength}')
    if gauss_width is not None:
        lineData.widthGauss[0] = gauss_width
        if verbose >= 1:
            print(f'Gaussian width overridden to: {gauss_width} km/s')
    if lorentz_width is not None:
        lineData.widthLorentz[0] = lorentz_width
        if verbose >= 1:
            print(f'Lorentzian width overridden to: {lorentz_width} km/s')
    if ffi is not None:
        lineData.fI[0] = ffi
        if verbose >= 1:
            print(f'Stokes I filling factor overridden to: {ffi}')
    if ffv is not None:
        lineData.fV[0] = ffv
        if verbose >= 1:
            print(f'Stokes V filling factor overridden to: {ffv}')
    if wavelength is not None:
        lineData.wl0 = wavelength
        if verbose >= 1:
            print(f'Reference wavelength overridden to: {wavelength} nm')
    if lande_g is not None:
        lineData.geff[0] = lande_g
        if verbose >= 1:
            print(f'Effective Lande g factor overridden to: {lande_g}')
    if limb_darkening is not None:
        lineData.limbDark = limb_darkening
        if verbose >= 1:
            print(f'Limb darkening coefficient overridden to: {limb_darkening}')
    if gravity_darkening is not None:
        lineData.gravDark = gravity_darkening
        if verbose >= 1:
            print(f'Gravity darkening coefficient overridden to: {gravity_darkening}')
    if beta is not None:
        lineData.beta[0] = beta
        if verbose >= 1:
            print(f'Beta parameter overridden to: {beta}')

    ###############################
    #initialize model
    
    #Generate wavelength grid for synthesis
    wlSynSet, nDataTot = mf.getWavelengthGrid(par.velRs, obsSet, lineData,
                                              verbose)
    
    #Rescale the Stokes I error bars, to incorporate the chi^2 scaling (indirectly)
    for obs in obsSet:
        obs.scaleIsig(par.chiScaleI)
    
    #initialize the stellar grid
    sGrid = geometryStellar.starGrid(par.nRingsStellarGrid, par.period,
                                     par.mass, par.radius, verbose)
    
    
    #initialize the magnetic geometry spherical harmonics from a file
    #of coefficients, or to a constant value (of 0).
    magGeom = magneticGeom.SetupMagSphHarmoics(sGrid, par.initMagFromFile,
                                               par.initMagGeomFile, par.lMax,
                                               par.magGeomType, verbose)
    
    #initialize the brightness map from a file, or set to the 'default brightness'
    briMap = brightnessGeom.SetupBrightMap(sGrid, par.initBrightFromFile,
                                           par.initBrightFile,
                                           par.defaultBright, verbose)
    
    
    ######################
    #Pre-calculate and save quantities that do not change during fitting iterations 
    #(but do change between rotation phases/observations)
    
    #Calculate projected stellar geometry parameters for each observed phase
    listGridView = geometryStellar.getListGridView(par, sGrid)
    
    #Magnetic vectors and their derivatives with respect to alpha, beta, 
    #gamma coefficients (the derivatives are constant throughout the program,
    #but the magnetic vectors vary when fitting)
    vecMagCart = magGeom.getAllMagVectorsCart()
    if(par.fitMag == 1):
        dMagCart0 = magGeom.getAllMagDerivsCart()
    else:
        dMagCart0 = 0.
        
    if(par.estimateStrenght == 1):
        #estimate observed equivalent widths
        meanEquivWidObs = readObs.getObservedEW(obsSet, lineData, verbose)
        mf.fitLineStrength(meanEquivWidObs, par, listGridView, vecMagCart,
                           dMagCart0, briMap, lineData, wlSynSet, verbose, lineMode)

    #Initialize synthetic spectra, pre-calculating some quantities that don't 
    #change when fitting (e.g. local profile shapes), at the cost of memory.
    setSynSpec = lineprofile.getAllProfDiriv(par, listGridView, vecMagCart,
                                             dMagCart0, briMap, lineData,
                                             wlSynSet)
    
    ############################################
    
    #setup constants for mem_iter
    constMem = memSimple.constantsMEM(par, briMap, magGeom, nDataTot)
    
    Data, sig2 = memSimple.packDataVector(obsSet, par.fitBri, par.fitMag)

    #If response matrix was pre-calculated above and won't need recalculating
    #(fitting only V with Voigt mode).
    #Note: UR mode uses numerical derivatives that change during fitting,
    #so the response matrix cannot be pre-calculated in that case.
    if((par.calcDV == 1) & (par.calcDI != 1) & (lineMode != 'UR')):
        allModeldIdV = memSimple.packResponseMatrix(setSynSpec, nDataTot,
                                                     constMem.npBriMap,
                                                     magGeom, par.magGeomType,
                                                     par.fitBri, par.fitMag)
        #in this case the problem is sufficiently linear that the response
        #matrix will not change.
        par.calcDV = 0
    else:
        allModeldIdV = 0
    
    #Extra weighting applied to the entropy terms
    weightEntropy = memSimple.setEntropyWeights(par, magGeom, sGrid)
    
    #Run the main fitting loop
    iIter, entropy, chi2, test, meanBright, meanBrightDiff, meanMag = \
         mf.mainFittingLoop(par, lineData, wlSynSet, sGrid, briMap, magGeom,
                            listGridView, dMagCart0, setSynSpec, constMem,
                            nDataTot, Data, sig2, allModeldIdV, weightEntropy,
                            verbose, outdir=outdir)

    #save final spherical harmonic coefficients
    magGeom.saveToFile(outpath('outMagCoeff' + num + '.dat'), compatibility=True)

    #save final brightness map to file
    brightnessGeom.saveMap(briMap, outpath('outBrightMap' + num + '.dat'))
    #Also generate and save the brightness map weighted by gravity darkening
    briMapGDark = brightnessGeom.brightMap(sGrid.clat, sGrid.long)
    briMapGDark.bright = briMap.bright * sGrid.gravityDarkening(lineData.gravDark)
    brightnessGeom.saveMap(briMapGDark, outpath('outBrightMapGDark' + num + '.dat'))

    #save final model spectra
    mf.saveModelProfs(par, setSynSpec, lineData, outpath('outLineModels' + num + '.dat'))

    #save exact observed datapoints used
    mf.saveObsUsed(obsSet, outpath('outObserved' + num + '.dat'))
    
    return iIter, entropy, chi2, test, meanBright, meanBrightDiff, meanMag



# Boilerplate for running the main function #
def cli():
    """Command-line interface entry point for ZDIpy."""
    import argparse

    parser = argparse.ArgumentParser(
        description='ZDIpy - Zeeman Doppler Imaging with Python',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Run with default config (config.yaml)
  %(prog)s

  # Run with specific config file
  %(prog)s --config my_config.yaml

  # Override stellar parameters
  %(prog)s --incl 60 --vsini 10.5 --period 5.2

  # Use Voigt mode instead of default UR
  %(prog)s --lineMode Voigt

  # Change fitting parameters
  %(prog)s --lmax 10 --chi2-target 0.8

  # Specify output suffix for parameter sweeps
  %(prog)s --incl 45 --output _i45

  # Save outputs to specific directory
  %(prog)s --outdir results/run1

  # Parameter sweep with organized output
  %(prog)s --incl 45 --outdir results/i45 --output _run1

  # Combine multiple overrides
  %(prog)s --config config.yaml --incl 75 --vsini 12 --lmax 12 --outdir results --output _test
        """)

    # Configuration file
    parser.add_argument('--config', type=str, default='config.yaml',
                       help='YAML configuration file (default: config.yaml)')

    # Stellar parameters
    stellar = parser.add_argument_group('Stellar parameters')
    stellar.add_argument('--incl', '--inclination', type=float, dest='inclination',
                        help='Stellar inclination (degrees)')
    stellar.add_argument('--vsini', type=float,
                        help='Projected rotational velocity (km/s)')
    stellar.add_argument('--period', type=float,
                        help='Rotation period (days)')
    stellar.add_argument('--dOmega', type=float,
                        help='Differential rotation (rad/day)')
    stellar.add_argument('--mass', type=float,
                        help='Stellar mass (solar masses)')
    stellar.add_argument('--radius', type=float,
                        help='Stellar radius (solar radii)')

    # Grid parameters
    grid = parser.add_argument_group('Grid parameters')
    grid.add_argument('--num-rings', type=int, dest='num_rings',
                     help='Number of surface rings')

    # Fitting parameters
    fitting = parser.add_argument_group('Fitting parameters')
    fitting.add_argument('--target-type', type=str, dest='target_type',
                        choices=['chi2', 'entropy'],
                        help='Target type for fitting (chi2 or entropy)')
    fitting.add_argument('--chi2-target', type=float, dest='chi2_target',
                        help='Target chi-squared value (when target-type=chi2)')
    fitting.add_argument('--entropy-target', type=float, dest='entropy_target',
                        help='Target entropy value (when target-type=entropy)')
    fitting.add_argument('--max-iterations', type=int, dest='max_iterations',
                        help='Maximum number of fitting iterations')
    fitting.add_argument('--test-aim', type=float, dest='test_aim',
                        help='Convergence test statistic target')

    # Magnetic field parameters
    magnetic = parser.add_argument_group('Magnetic field parameters')
    magnetic.add_argument('--lmax', type=int,
                         help='Maximum spherical harmonic order')
    magnetic.add_argument('--mag-geometry', type=str, dest='mag_geometry',
                         choices=['Full', 'Poloidal', 'PotTor', 'Potential'],
                         help='Magnetic geometry type')
    magnetic.add_argument('--fit-mag', action='store_true', dest='fit_mag',
                         help='Enable magnetic field fitting')
    magnetic.add_argument('--no-fit-mag', action='store_true', dest='no_fit_mag',
                         help='Disable magnetic field fitting')
    magnetic.add_argument('--mag-entropy-slope', type=float, dest='mag_entropy_slope',
                         help='Magnetic entropy slope parameter')
    magnetic.add_argument('--init-mag-from-file', action='store_true', dest='init_mag_from_file',
                         help='Initialize magnetic map from file')
    magnetic.add_argument('--init-mag-file', type=str, dest='init_mag_file',
                         help='Magnetic coefficients initialization file')

    # Brightness parameters
    brightness = parser.add_argument_group('Brightness parameters')
    brightness.add_argument('--fit-brightness', action='store_true', dest='fit_brightness',
                           help='Enable brightness map fitting')
    brightness.add_argument('--no-fit-brightness', action='store_true', dest='no_fit_brightness',
                           help='Disable brightness map fitting')
    brightness.add_argument('--chi2-scaling', type=float, dest='chi2_scaling',
                           help='Chi-squared scaling factor for Stokes I')
    brightness.add_argument('--default-brightness', type=float, dest='default_brightness',
                           help='Default brightness value (usually 1.0)')
    brightness.add_argument('--entropy-scaling', type=float, dest='entropy_scaling',
                           help='Brightness entropy scaling factor')
    brightness.add_argument('--entropy-type', type=int, dest='entropy_type', choices=[1, 2],
                           help='Brightness entropy type (1 or 2)')
    brightness.add_argument('--limiting-brightness', type=float, dest='limiting_brightness',
                           help='Maximum allowed brightness value')
    brightness.add_argument('--init-bright-from-file', action='store_true', dest='init_bright_from_file',
                           help='Initialize brightness map from file')
    brightness.add_argument('--init-bright-file', type=str, dest='init_bright_file',
                           help='Brightness map initialization file')

    # Line profile parameters
    line = parser.add_argument_group('Line profile parameters')
    line.add_argument('--lineMode', '--line-mode', type=str, dest='lineMode',
                     choices=['UR', 'Voigt'],
                     help='Line profile mode (default: UR)')
    line.add_argument('--auto-strength', action='store_true', dest='auto_strength',
                     default=None, help='Enable automatic line strength estimation from EW')
    line.add_argument('--no-auto-strength', action='store_false', dest='auto_strength',
                     help='Disable automatic line strength estimation')
    line.add_argument('--resolution', type=float,
                     help='Instrumental resolution R')
    line.add_argument('--velocity-start', type=float, dest='velocity_start',
                     help='Start velocity for line profile (km/s)')
    line.add_argument('--velocity-end', type=float, dest='velocity_end',
                     help='End velocity for line profile (km/s)')
    line.add_argument('--line-strength', type=float, dest='line_strength',
                     help='Line strength (kL, opacity ratio)')
    line.add_argument('--gauss-width', type=float, dest='gauss_width',
                     help='Gaussian width (km/s)')
    line.add_argument('--lorentz-width', type=float, dest='lorentz_width',
                     help='Lorentzian width (km/s)')
    line.add_argument('--ffi', '--filling-factor-I', type=float, dest='ffi',
                     help='Stokes I filling factor (0-1, default from config)')
    line.add_argument('--ffv', '--filling-factor-V', type=float, dest='ffv',
                     help='Stokes V filling factor (0-1, default from config)')
    line.add_argument('--wavelength', type=float,
                     help='Reference wavelength (nm)')
    line.add_argument('--lande-g', type=float, dest='lande_g',
                     help='Effective Lande g factor')
    line.add_argument('--limb-darkening', type=float, dest='limb_darkening',
                     help='Limb darkening coefficient')
    line.add_argument('--gravity-darkening', type=float, dest='gravity_darkening',
                     help='Gravity darkening coefficient')
    line.add_argument('--beta', type=float,
                     help='Beta parameter for line profile')

    # Observation parameters
    observation = parser.add_argument_group('Observation parameters')
    observation.add_argument('--jd-ref', '--jd-cycle-zero', type=float, dest='jd_ref',
                            help='Reference Julian date for cycle zero')

    # Output parameters
    output = parser.add_argument_group('Output parameters')
    output.add_argument('--outdir', '--output-dir', type=str, default='', dest='output_dir',
                       help='Output directory for all result files (default: current directory)')
    output.add_argument('--output', '--num', type=str, default='', dest='output_suffix',
                       help='Output file suffix (e.g., "_run1")')
    output.add_argument('-v', '--verbose', type=int, default=1, choices=[0, 1, 2],
                       help='Verbosity level (0=quiet, 1=normal, 2=debug)')

    args = parser.parse_args()

    # Load base configuration from file
    par = mf.readParamsZDI(args.config)

    # Apply command-line overrides

    # Stellar parameters
    if args.inclination is not None:
        par.inclination = args.inclination
        par.incRad = par.inclination / 180. * np.pi
        par.velEq = par.vsini / np.sin(par.incRad)

    if args.vsini is not None:
        par.vsini = args.vsini
        par.velEq = par.vsini / np.sin(par.incRad)

    if args.period is not None:
        par.period = args.period

    if args.dOmega is not None:
        par.dOmega = args.dOmega

    if args.mass is not None:
        par.mass = args.mass

    if args.radius is not None:
        par.radius = args.radius

    # Grid parameters
    if args.num_rings is not None:
        par.nRingsStellarGrid = args.num_rings

    # Fitting parameters
    if args.target_type is not None:
        par.targetForm = 'C' if args.target_type.lower() == 'chi2' else 'E'

    if args.chi2_target is not None:
        par.targetForm = 'C'
        par.targetValue = args.chi2_target

    if args.entropy_target is not None:
        par.targetForm = 'E'
        par.targetValue = args.entropy_target

    if args.max_iterations is not None:
        par.numIterations = args.max_iterations

    if args.test_aim is not None:
        par.test_aim = args.test_aim

    # Magnetic field parameters
    if args.lmax is not None:
        par.lMax = args.lmax

    if args.mag_geometry is not None:
        par.magGeomType = args.mag_geometry.lower()

    if args.fit_mag:
        par.fitMag = 1

    if args.no_fit_mag:
        par.fitMag = 0

    if args.mag_entropy_slope is not None:
        par.defaultBent = args.mag_entropy_slope

    if args.init_mag_from_file:
        par.initMagFromFile = 1

    if args.init_mag_file is not None:
        par.initMagGeomFile = args.init_mag_file

    # Brightness parameters
    if args.fit_brightness:
        par.fitBri = 1

    if args.no_fit_brightness:
        par.fitBri = 0

    if args.chi2_scaling is not None:
        par.chiScaleI = args.chi2_scaling

    if args.default_brightness is not None:
        par.defaultBright = args.default_brightness

    if args.entropy_scaling is not None:
        par.brightEntScale = args.entropy_scaling

    if args.entropy_type is not None:
        par.fEntropyBright = args.entropy_type

    if args.limiting_brightness is not None:
        par.maximumBright = args.limiting_brightness

    if args.init_bright_from_file:
        par.initBrightFromFile = 1

    if args.init_bright_file is not None:
        par.initBrightFile = args.init_bright_file

    # Line parameters
    if args.auto_strength is not None:
        par.estimateStrenght = int(args.auto_strength)

    if args.resolution is not None:
        par.instrumentRes = args.resolution

    if args.velocity_start is not None:
        par.velStart = args.velocity_start

    if args.velocity_end is not None:
        par.velEnd = args.velocity_end

    # Observation parameters
    if args.jd_ref is not None:
        par.jDateRef = args.jd_ref

    # Determine line mode (command-line overrides default)
    lineMode_arg = args.lineMode if args.lineMode is not None else 'UR'

    # Run main program
    main(par=par, verbose=args.verbose, lineMode=lineMode_arg, num=args.output_suffix,
         outdir=args.output_dir, line_strength=args.line_strength,
         gauss_width=args.gauss_width, lorentz_width=args.lorentz_width,
         ffi=args.ffi, ffv=args.ffv, wavelength=args.wavelength,
         lande_g=args.lande_g, limb_darkening=args.limb_darkening,
         gravity_darkening=args.gravity_darkening, beta=args.beta)


if __name__ == "__main__":
    cli()
