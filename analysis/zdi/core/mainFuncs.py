"""
Main functions for Zeeman Doppler Imaging (ZDI).

This module provides the core functionality for ZDI fitting, including:
- Parameter reading and configuration (readParamsZDI)
- Wavelength grid generation (getWavelengthGrid)
- Main fitting loop with Maximum Entropy Method (mainFittingLoop)
- Output file generation (saveModelProfs, saveObsUsed)
- Line strength fitting utilities (fitLineStrength, equivWidComp2)

The fitting process uses the Maximum Entropy Method (MEM) as described in
Skilling & Bryan (1984) to reconstruct stellar surface maps from
spectropolarimetric observations.

References:
    Skilling & Bryan (1984), MNRAS 211, 111
    Donati et al. (2006), MNRAS 370, 629
"""

import numpy as np
import os

# Speed of light in km/s
c = 2.99792458e5

class readParamsZDI:
    """
    Read input parameters for (Z)DI from YAML configuration files.

    YAML format provides easy parameter specification and supports parameter sweeps
    via command-line overrides.
    """
    def __init__(self, inParamsName):
        """
        Read model and control parameters from YAML file.

        Args:
            inParamsName (str): Path to YAML parameter file (.yaml or .yml)
        """
        try:
            import yaml
        except ImportError:
            print("ERROR: PyYAML is required for configuration files.")
            print("Install with: pip install pyyaml")
            import sys
            sys.exit(1)

        with open(inParamsName, 'r') as f:
            config = yaml.safe_load(f)

        # Stellar parameters
        self.inclination = float(config['stellar']['inclination'])
        self.vsini = float(config['stellar']['vsini'])
        self.period = float(config['stellar']['period'])
        self.dOmega = float(config['stellar']['dOmega'])
        self.mass = float(config['stellar']['mass'])
        self.radius = float(config['stellar']['radius'])

        # Grid parameters
        self.nRingsStellarGrid = int(config['grid']['num_rings'])

        # Fitting parameters
        fitting = config['fitting']
        self.targetForm = 'C' if fitting['target_type'].lower() == 'chi2' else 'E'
        self.targetValue = float(fitting['target_value'])
        self.numIterations = int(fitting['max_iterations'])
        self.test_aim = float(fitting['test_aim'])

        # Magnetic field parameters
        mag = config['magnetic']
        self.fitMag = int(mag['fit'])
        self.lMax = int(mag['lmax'])
        self.defaultBent = float(mag['entropy_slope'])
        self.magGeomType = str(mag['geometry'])
        self.initMagFromFile = int(mag['init_from_file'])
        self.initMagGeomFile = str(mag['init_file'])

        # Brightness parameters
        bri = config['brightness']
        self.fitBri = int(bri['fit'])
        self.chiScaleI = float(bri['chi2_scaling'])
        self.brightEntScale = float(bri['entropy_scaling'])
        self.fEntropyBright = int(bri['entropy_type'])
        self.defaultBright = float(bri['default_brightness'])
        self.maximumBright = float(bri['limiting_brightness'])
        self.initBrightFromFile = int(bri['init_from_file'])
        self.initBrightFile = str(bri['init_file'])

        # Line parameters
        line = config['line']
        self.estimateStrenght = int(line['auto_estimate_strength'])
        self.instrumentRes = float(line['resolution'])
        self.velStart = float(line['velocity_start'])
        self.velEnd = float(line['velocity_end'])

        # Line profile parameters (optional, for inline config)
        self.lineProfile = line.get('profile', None)

        # Observations
        obs = config['observations']
        self.jDateRef = float(obs['jd_cycle_zero'])

        # Parse observation profiles
        self.fnames = np.array([])
        self.jDates = np.array([])
        self.velRs = np.array([])
        self.numObs = 0

        for prof in obs['profiles']:
            self.fnames = np.append(self.fnames, [prof['filename']])
            self.jDates = np.append(self.jDates, [float(prof['julian_date'])])
            self.velRs = np.append(self.velRs, [float(prof['center_velocity'])])
            self.numObs += 1

            # Validation warnings
            if np.abs(self.jDateRef - self.jDates[self.numObs-1]) > 500.:
                print('Warning: possible miss-match between date and reference date {:} {:}'.format(
                    self.jDateRef, self.jDates[self.numObs-1]))
            if np.abs(self.velRs[self.numObs-1]) > 500.:
                print('Warning: extreme Vr read:{:}'.format(self.velRs[self.numObs-1]))

        # Post-processing: compute derived quantities
        self.incRad = self.inclination / 180. * np.pi
        self.velEq = self.vsini / np.sin(self.incRad)

        # Validate magnetic geometry type
        magGeomType = self.magGeomType.lower()
        if not(magGeomType == 'full' or magGeomType == 'poloidal'
               or magGeomType == 'pottor' or magGeomType == 'potential'):
            print(('ERROR: read an unrecognized magnetic geometry type ({:}).  '
                  +'Use one of: Full, Poloidal, PotTor, Potential').format(
                      self.magGeomType))
            import sys
            sys.exit()
        self.magGeomType = magGeomType

    def calcCycles(self, verbose=1):
        #Calculate rotation cycle/phase from the period and Julian dates
        self.cycleList = (self.jDates - self.jDateRef)/self.period
        if ((self.dOmega != 0.) & (verbose == 1)):
            print('equator-pole lap time: {:8.4f} days, or {:8.4f} rotation cycles'.format(2.*np.pi/self.dOmega, (2.*np.pi/self.dOmega)/self.period) )
            print('    observations span: {:8.4f} days, or {:8.4f} rotation cycles'.format(np.max(self.jDates)-np.min(self.jDates), np.max(self.cycleList)-np.min(self.cycleList)) )

    def setTarget(self):
        #Check whether to fit to a target chi^2 or to a target entropy
        if(self.targetForm == 'C'):
            self.fixedEntropy = 0
            self.chiTarget = self.targetValue
            self.ent_aim = -1e6
        elif(self.targetForm == 'E'):
            self.fixedEntropy = 1
            self.ent_aim = self.targetValue
            self.chiTarget = 1.0
        else:
            print('ERROR unknown format for goodness of fit target: {:}'.format(self.targetForm))
            import sys
            sys.exit()


    def setCalcdIdV(self, verbose=1):
    #Check which set of line profile to fit and which derivatives needs to be calculated
        self.calcDI = 0
        self.calcDV = 0
        if (self.fitBri == 1):
            self.calcDI = 1
        elif((self.fitBri > 1) | (self.fitBri < 0)):
             print("ERROR: invalid value of fitBri: {:}".format(self.fitBri))
        if (self.fitMag == 1):
            self.calcDV = 1
        elif((self.fitMag > 1) | (self.fitMag < 0)):
            print("ERROR: invalid value of fitMag: {:}".format(self.fitMag))
        if ((self.calcDI == 0) & (self.calcDV == 0)):
            if (verbose==1):
                print("Warning: no parameters to fit!")
            self.numIterations = 0
            #import sys
            #sys.exit()
        
        if ((self.fEntropyBright != 1) & (self.fEntropyBright != 2)):
            print('error unrecognized brightness entropy flag: {:}'.format(self.fEntropyBright))
            import sys
            sys.exit()


def getWavelengthGrid(velRs, obsSet, lineData, verbose=1):
    """
    Generate wavelength grids for spectral synthesis.

    Converts observed wavelength grids to the stellar rest frame using
    the radial velocity for each observation.

    Args:
        velRs: Array of radial velocities (km/s) for each observation
        obsSet: List of observation profile objects
        lineData: Line profile parameters (contains reference wavelength wl0)
        verbose: Verbosity level (default: 1)

    Returns:
        tuple: (wlSynSet, nDataTot)
            - wlSynSet: List of wavelength arrays in stellar rest frame
            - nDataTot: Total number of data points across all observations
    """
    wlSynSet = []
    nObs = 0
    nDataTot = 0
    for obs in obsSet:
        tmpWlSyn = (obs.wl - velRs[nObs])/c*lineData.wl0 + lineData.wl0
        wlSynSet += [tmpWlSyn]
        nObs += 1
        nDataTot += obs.wl.shape[0]
    
    return wlSynSet, nDataTot



def _process_single_phase(nObs, sGridView, spec, vecMagCart, dMagCart0, briMap,
                          lineData, calcDI, calcDV, instrumentRes):
    """
    Worker function to process a single observation phase.

    This function is designed to be called in parallel for each phase.
    It updates the spectrum and its derivatives, then applies instrumental convolution.

    Args:
        nObs: Phase index
        sGridView: Stellar geometry for this phase
        spec: Spectrum object for this phase
        vecMagCart: Magnetic field vectors (Cartesian)
        dMagCart0: Magnetic field derivative array
        briMap: Brightness map
        lineData: Line profile parameters
        calcDI: Flag for calculating Stokes I derivatives
        calcDV: Flag for calculating Stokes V derivatives
        instrumentRes: Instrumental resolution

    Returns:
        tuple: (nObs, spec) - Phase index and updated spectrum object
    """
    # Calculate spectrum and derivatives for this phase
    spec.updateIntProfDeriv(sGridView, vecMagCart, dMagCart0, briMap,
                           lineData, calcDI, calcDV)
    # Apply instrumental convolution
    spec.convolveIGnumpy(instrumentRes)

    return nObs, spec


def mainFittingLoop(par, lineData, wlSynSet, sGrid, briMap, magGeom, listGridView,
                    dMagCart0, setSynSpec, coMem, nDataTot, Data, sig2,
                    allModeldIdV, weightEntropy, verbose=1, outdir=''):
    """
    Main MEM fitting loop for ZDI reconstruction.

    Iteratively fits stellar surface maps (brightness and/or magnetic field)
    to spectropolarimetric observations using Maximum Entropy regularization.
    The loop continues until convergence criteria are met or maximum iterations
    reached.

    The fitting process:
    1. Compute synthetic spectra for all phases (parallelized)
    2. Update response matrix for derivatives
    3. Run MEM iteration to update surface maps
    4. Check convergence (chi² target or entropy target)

    Args:
        par: Parameters object (from readParamsZDI)
        lineData: Line profile parameters
        wlSynSet: List of wavelength grids for each observation
        sGrid: Stellar surface grid
        briMap: Brightness map object
        magGeom: Magnetic geometry (spherical harmonic coefficients)
        listGridView: List of viewing geometries for each phase
        dMagCart0: Magnetic field derivatives array
        setSynSpec: List of synthetic spectrum objects
        coMem: MEM constants object
        nDataTot: Total number of data points
        Data: Observed data array
        sig2: Variance array (sigma²)
        allModeldIdV: Response matrix for derivatives
        weightEntropy: Entropy weight array
        verbose: Verbosity level (default: 1)
        outdir: Output directory path (default: current directory)

    Returns:
        tuple: (iIter, entropy, chi2nu, test, meanBright, meanBrightDiff, meanMag)
            - iIter: Number of iterations performed
            - entropy: Final entropy value
            - chi2nu: Final reduced chi-squared
            - test: Final convergence test statistic
            - meanBright: Mean surface brightness
            - meanBrightDiff: Mean brightness deviation from default
            - meanMag: Mean magnetic field strength (Gauss)

    Notes:
        Phase processing is parallelized using joblib for performance.
        Convergence is determined by the 'test' statistic falling below testAim.
    """
    import core.memSimple3 as memSimple
    import core.lineprofileVoigt as lineprofile
    import os
    from joblib import Parallel, delayed

    chi_aim = par.chiTarget*float(coMem.nDataTotIV)
    if (par.fixedEntropy == 1):
        target_aim = par.ent_aim
    else:
        target_aim = chi_aim

    # Construct output file path
    fitSummaryPath = os.path.join(outdir, 'outFitSummary.txt') if outdir else 'outFitSummary.txt'
    fOutFitSummary = open(fitSummaryPath, 'w')

    #Initialize goodness of fit and convergence parameters
    Chi2 = chi2nu = 0.0
    entropy = 0.0
    test = 1.0
    meanBright = meanBrightDiff = meanMag = 0.0
    iIter = 0
    bConverged = False

    #loop over fitting iterations
    #this version better allows for fitting to target entropy or chi^2
    while ((iIter < par.numIterations) and (bConverged == False)):
        
        #Compute set of new spectra and derivatives
        iIter += 1
        if (iIter > 1):
            memSimple.unpackImageVector(Image, briMap, magGeom, par.magGeomType,
                                        par.fitBri, par.fitMag)
        
        #First get magnetic vectors (their derivatives can be pre-calculated)
        vecMagCart = magGeom.getAllMagVectorsCart()

        # Parallel processing of all observation phases
        # Each phase is independent and can be computed concurrently
        results = Parallel(n_jobs=-1, backend='loky')(
            delayed(_process_single_phase)(
                nObs,
                listGridView[nObs],
                setSynSpec[nObs],
                vecMagCart,
                dMagCart0,
                briMap,
                lineData,
                par.calcDI,
                par.calcDV,
                par.instrumentRes
            )
            for nObs in range(len(par.cycleList))
        )

        # Update setSynSpec with the parallel results
        for nObs, spec in results:
            setSynSpec[nObs] = spec
        #finished computing spectra and derivatives
    
        #Pack the input arrays for mem_iter
        allModelIV = memSimple.packModelVector(setSynSpec, par.fitBri, par.fitMag)
        Image = memSimple.packImageVector(briMap, magGeom, par.magGeomType,
                                          par.fitBri, par.fitMag)
        if ((par.calcDI == 1) | (par.calcDV == 1)):
            allModeldIdV = memSimple.packResponseMatrix(setSynSpec, nDataTot,
                                    coMem.npBriMap, magGeom, par.magGeomType,
                                    par.calcDI, par.calcDV)
    
        #Call the mem_iter routine controlling the fit.  This returns the entropy, Chi2, test 
        # for the current model, and then proposes a new best fit model in Image
        entropy, Chi2, test, Image, entStand, entFF, entMag = \
            memSimple.mem_iter(coMem.n1Model, coMem.n2Model, coMem.nModelTot, \
                               Image, Data, allModelIV, sig2, allModeldIdV, \
                               weightEntropy, par.defaultBright, par.defaultBent, \
                               par.maximumBright, target_aim, par.fixedEntropy)
        
        meanBright = np.sum(briMap.bright*sGrid.area)/np.sum(sGrid.area)
        meanBrightDiff = np.sum(np.abs(briMap.bright-par.defaultBright)*sGrid.area)/np.sum(sGrid.area)
        absMagCart = np.sqrt(vecMagCart[0,:]**2 + vecMagCart[1,:]**2 + vecMagCart[2,:]**2)
        meanMag = np.sum(absMagCart*sGrid.area)/np.sum(sGrid.area)
        
        #evaluate some convergence criteria:
        if (par.fixedEntropy == 1):
            bConverged = ((entropy >= par.ent_aim*1.001) and (test < par.test_aim) and (iIter > 2))
        else:
            bConverged = ((Chi2 <= chi_aim*1.001) and (test < par.test_aim))
        if (coMem.nDataTotIV > 0): #protect against fitting nothing
            chi2nu = Chi2/float(coMem.nDataTotIV)
        else:
            chi2nu = Chi2
        
        if(verbose == 1):
            print('it {:3n}  entropy {:13.5f}  chi2 {:10.6f}  Test {:10.6f} meanBright {:10.7f} meanSpot {:10.7f} meanMag {:10.4f}'.format(iIter, entropy, chi2nu, test, meanBright, meanBrightDiff, meanMag) )
        fOutFitSummary.write('it {:3n}  entropy {:13.5f}  chi2 {:10.6f}  Test {:10.6f} meanBright {:10.7f} meanSpot {:10.7f} meanMag {:10.4f}\n'.format(iIter, entropy, chi2nu, test, meanBright, meanBrightDiff, meanMag) )
        if((verbose == 1) and (bConverged == True)):
            print('Success: sufficiently small value of Test achieved')

    #In case this was run with no iterations, just calculate the model diagonstics
    if(iIter == 0):
        allModelIV = memSimple.packModelVector(setSynSpec, par.fitBri, par.fitMag)
        chi2nu = np.sum((allModelIV - Data)**2/sig2)/float(coMem.nDataTotIV)

        Image = memSimple.packImageVector(briMap, magGeom, par.magGeomType,
                                          par.fitBri, par.fitMag)
        if(par.fitBri == 1 or par.fitMag == 1):
            entropy, tmpgS, tmpggS, tmp3, tmp4, SI1, SI2, SB \
                = memSimple.get_s_grads(coMem.n1Model, coMem.n2Model, coMem.nModelTot,
                                        Image, weightEntropy, par.defaultBright,
                                        par.defaultBent, par.maximumBright)
        
        meanBright = np.sum(briMap.bright*sGrid.area)/np.sum(sGrid.area)
        meanBrightDiff = np.sum(np.abs(briMap.bright-par.defaultBright)*sGrid.area) \
                         /np.sum(sGrid.area)
        vecMagCart = magGeom.getAllMagVectorsCart()
        absMagCart = np.sqrt(vecMagCart[0,:]**2 + vecMagCart[1,:]**2 + vecMagCart[2,:]**2)
        meanMag = np.sum(absMagCart*sGrid.area)/np.sum(sGrid.area)

    if(verbose != 1 and par.numIterations > 0) or (verbose == 1 and iIter == 0):
        print('it {:3n}  entropy {:13.5f}  chi2 {:10.6f}  Test {:10.6f} meanBright {:10.7f} meanSpot {:10.7f} meanMag {:10.4f}'.format(iIter, entropy, chi2nu, test, meanBright, meanBrightDiff, meanMag) )
        fOutFitSummary.write('it {:3n}  entropy {:13.5f}  chi2 {:10.6f}  Test {:10.6f} meanBright {:10.7f} meanSpot {:10.7f} meanMag {:10.4f}\n'.format(iIter, entropy, chi2nu, test, meanBright, meanBrightDiff, meanMag) )
    fOutFitSummary.close()
    
    return iIter, entropy, chi2nu, test, meanBright, meanBrightDiff, meanMag


def saveModelProfs(par, setSynSpec, lineData, saveName):
    #save final model spectra
    fOutputSpec = open(saveName,'w')
    nPhase=0
    for spec in setSynSpec:
        wl = (spec.wl-lineData.wl0)/lineData.wl0*c+par.velRs[nPhase]  #velocity in observer rest frame
        fOutputSpec.write('#cycle %f\n' % (par.cycleList[nPhase]))
        for i in range(spec.wl.shape[0]):
            fOutputSpec.write('%e %e %e\n' % (wl[i], spec.IIc[i], spec.VIc[i]) )
        fOutputSpec.write('\n')
    
        #And save in individual files as ZDI input ready, LSD profile format
        sigmaOut = 1e-8
        fOutLDS = open(par.fnames[nPhase].strip()+'.model', 'w')
        fOutLDS.write('#synthetic prof cycle %f\n' % (par.cycleList[nPhase]))
        fOutLDS.write('%i %i \n' % (spec.wl.shape[0], 6))
        for i in range(spec.wl.shape[0]):
            fOutLDS.write('%f %e %e %e %e %e %e\n' % (wl[i],  spec.IIc[i], sigmaOut, spec.VIc[i], sigmaOut, 0., sigmaOut) )
        fOutLDS.close()
        #########################################################################
        ##And save as ZDI input ready, LSD profile format with Gaussian noise.
        #sigmaIOut = 1e-4
        #sigmaVOut = 1e-5
        #fOutLDS = open(par.fnames[nPhase].strip()+'.modelN', 'w')
        #fOutLDS.write('#synthetic prof cycle %f\n' % (par.cycleList[nPhase]))
        #fOutLDS.write('%i %i \n' % (spec.wl.shape[0], 6))
        #for i in range(spec.wl.shape[0]):
        #    #fOutLDS.write('%f %e %e %e %e %e %e\n' % (wl[i],  spec.IIc[i]+noiseI[i], sigmaIOut, spec.VIc[i]+noiseV[i], sigmaVOut, 0.+noiseN[i], sigmaVOut) )
        #    noiseI = np.random.normal(spec.IIc[i], sigmaIOut)
        #    noiseV = np.random.normal(spec.VIc[i], sigmaVOut)
        #    noiseN = np.random.normal(0.0, sigmaVOut)
        #    fOutLDS.write('%f %e %e %e %e %e %e\n' % (wl[i],  noiseI, sigmaIOut, noiseV, sigmaVOut, noiseN, sigmaVOut) )
        #fOutLDS.close()
        ##########################################################################
    
        nPhase += 1
    fOutputSpec.close()


def saveObsUsed(obsSet, fName):
    outObserved = open(fName,'w')
    for tmpObs in obsSet:
        for i in range(tmpObs.wl.shape[0]):
            outObserved.write('%e %e %e %e %e\n' % (tmpObs.wl[i], tmpObs.specI[i], tmpObs.specIsig[i], tmpObs.specV[i], tmpObs.specVsig[i]))
        outObserved.write('\n')
    outObserved.close()
 
    
###############################
def equivWidComp2(lineStr, meanEquivWidObs, setSynSpec, lineData):
    #Calculate the difference between a scaled synthetic profile
    #equivalent width and an input observed equivalent width.
    #Mostly for use when fitting line strength by equivalent width.
    lineStr0 = lineData.str[0]
    nObs=0
    meanEW = 0.
    for spec in setSynSpec:

        scaleI = 1. - (1. - spec.IIc)*(lineStr/lineStr0)
        equivWidApprox = 0.
        for i in range(spec.wl.shape[0]-1):
            equivWidApprox += (1.-scaleI[i])*(spec.wl[i+1]-spec.wl[i])
        equivWidApprox += (1.-scaleI[-1])*(spec.wl[-1]-spec.wl[-2])
        meanEW += equivWidApprox

        nObs += 1
    meanEW /= float(nObs)
    diffEW = np.abs(meanEquivWidObs - meanEW)
    return diffEW


def fitLineStrength(meanEquivWidObs, par, listGridView, vecMagCart, dMagCart0, briMap, lineData, wlSynSet, verbose=1, lineMode='Voigt'):
    """
    Try fitting the model line strength by matching equivalent widths.

    Match the model equivalent width to the mean observed equivalent width.
    Since the simple brightness model used in this code cannot change
    the equivalent width of a line, these quantities should generally match.

    Args:
        meanEquivWidObs (float): Mean observed equivalent width
        par: Parameter object
        listGridView: List of grid views
        vecMagCart: Magnetic vectors
        dMagCart0: Magnetic derivatives
        briMap: Brightness map
        lineData: Line data object
        wlSynSet: Wavelength synthesis set
        verbose (int): Verbosity level
        lineMode (str): Line profile mode ('Voigt' or 'UR')
    """
    from scipy.optimize import minimize_scalar

    # Import the appropriate line profile module based on mode
    if lineMode == 'UR':
        import core.lineprofileUnnoR as lineprofile
    else:
        import core.lineprofileVoigt as lineprofile

    if(verbose == 1):
        print('fitting line strength (by equivalent width) using {:s} mode'.format(lineMode))

    # Generate a set of spectra, then re-scale them (saves recalculating full spectra).
    # Valid for Gaussian or Voigt local profiles, and also works for UR mode
    nObs = 0
    setSynSpec = []
    for phase in par.cycleList:
        spec = lineprofile.diskIntProfAndDeriv(listGridView[nObs], vecMagCart, dMagCart0, briMap, lineData, par.velEq, wlSynSet[nObs], 0, 0)
        spec.convolveIGnumpy(par.instrumentRes)
        setSynSpec += [spec]
        nObs += 1

    # Use adaptive bracketing based on initial line strength
    # This handles both Voigt (~0.6) and UR (~10) parameter scales
    str_init = lineData.str[0]
    bracket_low = str_init * 0.01
    bracket_mid = str_init
    bracket_high = str_init * 100.0

    # For robustness, ensure brackets are valid
    if bracket_low <= 0:
        bracket_low = 1e-6

    try:
        fitLineStr = minimize_scalar(equivWidComp2,
                                     bracket=(bracket_low, bracket_mid, bracket_high),
                                     method='brent',
                                     tol=1e-5,
                                     args=(meanEquivWidObs, setSynSpec, lineData))

        if(verbose == 1):
            ewidth = equivWidComp2(fitLineStr.x, 0, setSynSpec, lineData)
            print('best match line strength is {:f} (ew {:f})'.format(fitLineStr.x, ewidth))
        lineData.str[0] = fitLineStr.x

    except ValueError as e:
        if verbose >= 1:
            print('Warning: Line strength optimization failed with bracketing error.')
            print('Using initial line strength value: {:f}'.format(str_init))
            print('Consider manually adjusting line strength in model file.')
        # Keep original value if optimization fails
############################################

