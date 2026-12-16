"""
Unno-Rachkovski line profile calculations for Zeeman Doppler Imaging.

This module implements the Unno-Rachkovski solution for polarized radiative
transfer in spectral lines within a Milne-Eddington atmosphere model.

The implementation follows Landi Degl'Innocenti & Landolfi (2004)
"Polarization in Spectral Lines" and includes:
- Full Stokes parameter calculation (I, Q, U, V)
- Zeeman splitting with magnetic area filling factors
- Limb and gravity darkening
- Numerical derivatives for optimization

References:
    Unno (1956) - Classical formulation
    Rachkovsky (1962) - Polarized radiative transfer
    Landi Degl'Innocenti & Landolfi (2004) - Modern treatment
    Morin et al. (2008b) - Magnetic area filling factors
"""

import numpy as np

# The convolution with an instrumental profile can either be done explicitly,
# once disk integrated profiles have been calculated, or it can be included in
# the local line profile if the local profile is a Voigt (or a Gaussian).
# Including the instrumental profile in the local line profile is more efficient
# and accurate, but may not be valid for more sophisticated line models.
explicitConvolution = True

c = 2.99792458e5  # speed of light in km/s


class lineData:
    """
    Container for spectral line model parameters.

    Reads and stores parameters for Unno-Rachkovski line profile modeling
    from an input file or YAML configuration dictionary.

    Parameters (from file or YAML):
        wavelength: Central wavelength (nm)
        strength: Line strength (kL, ratio of line to continuum opacity)
        beta: Source function slope (0 = auto from limb darkening)
        gauss_width: Gaussian width (km/s, Doppler broadening)
        lorentz_width: Lorentzian width (km/s, collisional broadening)
        lande_g: Landé g-factor
        limb_darkening: Limb darkening coefficient
        filling_factor_I: Stokes I filling factor (0-1)
        filling_factor_V: Stokes V filling factor (0-1)
        gravity_darkening: Gravity darkening coefficient (optional)

    Attributes:
        wl0 (ndarray): Central wavelength(s) in nm
        str (ndarray): Line strength parameter(s)
        beta (ndarray): Source function slope(s)
        widthGauss (ndarray): Gaussian width(s) in km/s
        widthLorentz (ndarray): Lorentzian width(s) (normalized)
        g (ndarray): Landé g-factor(s)
        limbDark (ndarray): Limb darkening coefficient(s)
        fI (ndarray): Stokes I filling factor(s)
        fV (ndarray): Stokes V filling factor(s)
        gravDark (ndarray): Gravity darkening coefficient(s)
        numLines (int): Number of spectral lines
        instRes (float): Instrumental resolution R
    """

    def __init__(self, source, instRes=-1.):
        """
        Initialize lineData from file or YAML config dictionary.

        Args:
            source (str or dict): Path to line parameter file, or dictionary
                                  from YAML config (line.profile section)
            instRes (float): Instrumental resolution R (λ/Δλ).
                           Negative values indicate no convolution.

        Note:
            Currently only single-line profiles are supported.
        """
        self.instRes = instRes

        if isinstance(source, dict):
            self._init_from_dict(source)
        else:
            self._init_from_file(source)

    def _init_from_dict(self, config):
        """Initialize from YAML configuration dictionary."""
        self.numLines = 1

        # Read parameters from config dict
        wl0 = float(config['wavelength'])
        strength = float(config['strength'])
        widthGauss = float(config['gauss_width'])
        widthLorentz = float(config['lorentz_width'])
        lande_g = float(config['lande_g'])
        limbDark = float(config['limb_darkening'])
        gravDark = float(config.get('gravity_darkening', 0.0))
        beta = float(config.get('beta', 0.0))
        fI = float(config.get('filling_factor_I', 1.0))
        fV = float(config.get('filling_factor_V', 1.0))

        # Validate filling factors
        if fI > 1.0:
            print('Warning: too large I filling factor:', fI, 'defaulting to 1')
            fI = 1.0
        if fI < 0.0:
            print('Warning: too small I filling factor:', fI, 'defaulting to 0')
            fI = 0.0
        if fV > 1.0:
            print('Warning: too large V filling factor:', fV, 'defaulting to 1')
            fV = 1.0
        if fV < 0.0:
            print('Warning: too small V filling factor:', fV, 'defaulting to 0')
            fV = 0.0

        # Calculate beta from limb darkening if not specified
        if beta <= 0.0:
            beta = limbDark / (1 - limbDark)
            print('Using source function slope beta calculated from limb darkening:', beta)

        # Store as arrays (for compatibility with multi-line code)
        self.wl0 = np.array([wl0])
        self.str = np.array([strength])
        self.beta = np.array([beta])
        self.widthGauss = np.array([widthGauss])
        self.widthLorentz = np.array([widthLorentz / widthGauss])  # Normalize
        self.g = np.array([lande_g])
        self.limbDark = np.array([limbDark])
        self.fI = np.array([fI])
        self.fV = np.array([fV])
        self.gravDark = np.array([gravDark])

    def _init_from_file(self, inFileName):
        """Initialize from legacy file format."""
        # Initialize lists for efficient accumulation
        wl0_list = []
        str_list = []
        beta_list = []
        widthGauss_list = []
        widthLorentz_list = []
        g_list = []
        limbDark_list = []
        fI_list = []
        fV_list = []
        gravDark_list = []
        self.numLines = 0

        # Read line parameters from file
        inFile = open(inFileName, 'r')
        for line in inFile:
            # Check for comments (ignoring white-space)
            if (line.strip()[0] != '#'):
                self.numLines += 1
                parts = line.split()

                # Central wavelength of the line (in nm)
                wl0_list.append(float(parts[0]))

                # Line strength (depth) of the line
                str_list.append(float(parts[1]))

                # Slope of the Planck function with optical depth
                beta_val = float(parts[2])

                # Line Gaussian Doppler width in velocity units
                widthGauss_val = float(parts[3])
                widthGauss_list.append(widthGauss_val)

                # Line Lorentzian width factor (normalized)
                widthLorentz_list.append(float(parts[4]) / widthGauss_val)

                # Effective Landé g factor for the line
                g_list.append(float(parts[5]))

                # Limb darkening coefficient for the star
                limbDark_val = float(parts[6])
                limbDark_list.append(limbDark_val)

                # Filling factors
                fI_val = float(parts[7])
                fV_val = float(parts[8])

                # Validate filling factors
                if fI_val > 1.0:
                    print('Warning: too large I filling factor:', fI_val,
                          'defaulting to 1')
                    fI_val = 1.0
                if fI_val < 0.0:
                    print('Warning: too small I filling factor:', fI_val,
                          'defaulting to 0')
                    fI_val = 0.0
                if fV_val > 1.0:
                    print('Warning: too large V filling factor:', fV_val,
                          'defaulting to 1')
                    fV_val = 1.0
                if fV_val < 0.0:
                    print('Warning: too small V filling factor:', fV_val,
                          'defaulting to 0')
                    fV_val = 0.0

                fI_list.append(fI_val)
                fV_list.append(fV_val)

                # Gravity darkening coefficient
                try:
                    gravDark_list.append(float(parts[9]))
                except (ValueError, IndexError):
                    gravDark_list.append(0.0)

                # Calculate beta from limb darkening if not specified
                if beta_val <= 0.0:
                    beta_val = limbDark_val / (1 - limbDark_val)
                    print('Using source function slope beta calculated from limb darkening:',
                          beta_val)
                beta_list.append(beta_val)

        # Convert lists to numpy arrays
        self.wl0 = np.array(wl0_list)
        self.str = np.array(str_list)
        self.beta = np.array(beta_list)
        self.widthGauss = np.array(widthGauss_list)
        self.widthLorentz = np.array(widthLorentz_list)
        self.g = np.array(g_list)
        self.limbDark = np.array(limbDark_list)
        self.fI = np.array(fI_list)
        self.fV = np.array(fV_list)
        self.gravDark = np.array(gravDark_list)

        if self.numLines > 1:
            print('ERROR: inputting multiple spectral lines not currently supported!')


def limbDarkening(coeffEta, angle):
    """
    Calculate limb darkening using a linear limb darkening law.

    Based on the linear limb darkening law from Gray (2005), eq. 17.11:
    I(μ)/I(1) = 1 - coeffEta + coeffEta * μ
    where μ = cos(angle)

    Args:
        coeffEta (float or ndarray): Limb darkening coefficient
        angle (float or ndarray): Angle between line-of-sight and surface normal (radians)

    Returns:
        float or ndarray: Limb darkening factor
    """
    limbD = 1. - coeffEta + coeffEta * np.cos(angle)
    return limbD


def VoigtFaradayHumlicek(wlGaussNorm, widthLorentz):
    """
    Compute Voigt and Faraday-Voigt functions using Humlicek's algorithm.

    This function calculates the complex Faddeeva function w(z) where:
    - Real part = Voigt profile (absorption)
    - Imaginary part = 2 × Faraday-Voigt profile (anomalous dispersion)

    The algorithm is from Humlicek (1982), J. Quant. Spec. Rad. Trans.,
    vol 27, 437, and is accurate to ~10⁻⁴ relative precision everywhere.

    Args:
        wlGaussNorm (ndarray): Distance from line center normalized by
                              Gaussian width (can be multidimensional)
        widthLorentz (float): Lorentzian width normalized by Gaussian width

    Returns:
        ndarray (complex): Complex Voigt-Faraday function values
    """
    w4 = np.zeros(wlGaussNorm.shape, dtype=complex)

    # Note on interpretation of the Lorentzian width: from Gray eq. 11.47,
    # total gamma, normalized by Gaussian width *4pi, but in frequency.
    # The gamma damping coefficients are in frequency, and in the opacity
    # profile gamma is divided by 4pi (for angular frequency, e.g. eq. 11.7).

    z = widthLorentz - 1j * wlGaussNorm
    zz = z * z
    s = np.abs(wlGaussNorm) + widthLorentz

    # Region 1: s >= 15.0
    con1 = np.where(s >= 15.0)
    zt = z[con1]
    w4[con1] = 0.56418958355 * zt / (0.5 + zt * zt)

    # Region 2: 5.5 <= s < 15.0
    con2 = np.where((s >= 5.5) & (s < 15.0))
    zt = z[con2]
    zzt = zz[con2]
    w4[con2] = zt * (1.4104739589 + 0.56418958355 * zzt) / \
               ((3.0 + zzt) * zzt + 0.7499999999)

    # Region 3: Lorentz-dominated, s < 5.5
    con3 = np.where((widthLorentz >= 0.195 * np.abs(wlGaussNorm) - 0.176) & (s < 5.5))
    zt = z[con3]
    w4[con3] = (16.4954955 + zt * (20.2093334 +
                   zt * (11.9648172 + zt * (3.77898687 +
                   zt * 0.564223565)))) / (16.4954955 +
                   zt * (38.8236274 + zt * (39.2712051 +
                   zt * (21.6927370 + zt * (6.69939801 + zt)))))

    # Region 4: Doppler-dominated (remaining points)
    con4 = np.where(w4 == 0. + 0j)
    zt = z[con4]
    zzt = zz[con4]
    w4[con4] = np.exp(zzt) - zt * (36183.30536 - zzt *
                   (3321.990492 - zzt * (1540.786893 - zzt *
                   (219.0312964 - zzt * (35.76682780 - zzt *
                   (1.320521697 - zzt * 0.5641900381)))))) / \
                   (32066.59372 - zzt * (24322.84021 - zzt *
                   (9022.227659 - zzt * (2186.181081 - zzt *
                   (364.2190727 - zzt * (61.57036588 - zzt *
                   (1.841438936 - zzt)))))))

    return w4


def UnnoProf(widthGauss, widthLorentz, lineData, wls, viewAngle, Bmod, Btheta):
    """
    Calculate Zeeman-split line profile using the Unno-Rachkovsky solution.

    This implements the full Unno-Rachkovsky solution for polarized radiative
    transfer in a Milne-Eddington atmosphere. The formulation follows
    Landi Degl'Innocenti & Landolfi (2004) "Polarization in Spectral Lines".

    Physics:
        - Milne-Eddington atmosphere: grey opacity, linear source function
          B(τ) = B₀(1 + βτ)
        - Zeeman triplet splitting: π (linear) and σ± (circular) components
        - Full Stokes vector calculation (I, Q, U, V)
        - Magnetic area filling factors for mixed magnetic/non-magnetic regions

    Args:
        widthGauss (float): Gaussian Doppler width in km/s
        widthLorentz (float): Lorentzian width normalized by Gaussian width
        lineData (lineData): Line parameter object
        wls (ndarray): Wavelength grid in nm
        viewAngle (float or ndarray): Angle between LOS and surface normal (radians)
        Bmod (float or ndarray): Magnetic field magnitude in Gauss
        Btheta (float or ndarray): Angle between LOS and B-field vector (radians)

    Returns:
        tuple: (sI, sV) - Stokes I and V profiles normalized to continuum

    Notes:
        - Currently Q and U are set to zero (magneticPositionAngle = 0)
        - Uses simple Zeeman triplet pattern
        - Assumes linear source function with slope β
    """
    magneticPositionAngle = 0.0  # Since we don't care about Q and U, fix to 0
    kL = lineData.str
    scaleLine = 1.0

    mu = np.cos(viewAngle)  # Angle between LOS and surface normal

    # For a grey Milne-Eddington atmosphere:
    # In the grey case S(τ) = B(τ) = (3F)/(4π)*(τ + 2/3) = F/(2π)*(3/2*τ + 1)
    # and in the grey case (really in general) F = σ*T_eff^4
    # For the Unno model, B(τ) = B₀*(1 + β*τ)
    # => β = 3/2 and B₀ = F/(2π) = σ*T_eff^4/(2π)
    beta = lineData.beta[0]

    theta = Btheta  # Angle between line-of-sight and local B vector
    chi = magneticPositionAngle

    # Constant e/(4π m_e c²) for units of B in G (cgs) and wavelength in nm
    zeemanConst = 4.66864e-12

    # Assume a simple triplet splitting pattern here
    g1 = lineData.g[0]
    # Displacement of the sigma components
    wlBsig = zeemanConst * g1 * lineData.wl0[0]**2 * Bmod / lineData.fV

    widthGaussWl = (widthGauss / c * lineData.wl0[0])

    # Convert wavelength grid to distances from line center in Gaussian widths
    wlGaussNorm = (wls - lineData.wl0[0]) / widthGaussWl
    wlGaussNormL = (wls - lineData.wl0[0] + wlBsig) / widthGaussWl
    wlGaussNormR = (wls - lineData.wl0[0] - wlBsig) / widthGaussWl

    # Pi component of the Zeeman triplet
    W = VoigtFaradayHumlicek(wlGaussNorm, widthLorentz)
    etaP = W.real / (np.sqrt(np.pi) * widthGauss)  # Normalization for unit area in km/s
    rhoP = W.imag / (np.sqrt(np.pi) * widthGauss)

    # Left sigma component of the Zeeman triplet
    W = VoigtFaradayHumlicek(wlGaussNormL, widthLorentz)
    etaL = W.real / (np.sqrt(np.pi) * widthGauss)
    rhoL = W.imag / (np.sqrt(np.pi) * widthGauss)

    # Right sigma component of the Zeeman triplet
    W = VoigtFaradayHumlicek(wlGaussNormR, widthLorentz)
    etaR = W.real / (np.sqrt(np.pi) * widthGauss)
    rhoR = W.imag / (np.sqrt(np.pi) * widthGauss)

    # From Landi Degl'Innocenti & Landolfi (2004): Eqs 9.32 & 9.39
    # with etaQ = k_Q = kL*h_Q and rhoQ = f_Q = kL*r_Q  (and "etaI" = 1 + k_I)
    etaI = 1.0 + kL * 0.5 * (etaP * np.sin(theta)**2 +
                   0.5 * (etaL + etaR) * (1 + np.cos(theta)**2))  # Really 1 + etaI
    etaQ = kL * 0.5 * (etaP - 0.5 * (etaL + etaR)) * np.sin(theta)**2 * np.cos(2. * chi)
    # etaU = kL * 0.5 * (etaP - 0.5 * (etaL + etaR)) * np.sin(theta)**2 * np.sin(2. * chi)  # = 0
    etaV = kL * 0.5 * (etaR - etaL) * np.cos(theta)

    rhoQ = kL * 0.5 * (rhoP - 0.5 * (rhoL + rhoR)) * np.sin(theta)**2 * np.cos(2. * chi)
    # rhoU = kL * 0.5 * (rhoP - 0.5 * (rhoL + rhoR)) * np.sin(theta)**2 * np.sin(2. * chi)  # = 0
    rhoV = kL * 0.5 * (rhoR - rhoL) * np.cos(theta)

    # From Table 9.5 near Eqs 9.110
    # Delta = (etaI**2)*(etaI**2 + rhoQ**2 + rhoU**2 + rhoV**2 - etaQ**2
    #                    - etaU**2 - etaV**2) - (etaQ*rhoQ + etaU*rhoU + etaV*rhoV)**2

    # Eqs 9.110 and 9.112 for continuum (Ic) normalized parameters
    # Full equations for all Stokes parameters (commented out):
    # sI = (1. + (beta*mu)/Delta*etaI*(etaI**2 + rhoQ**2 + rhoU**2 + rhoV**2))/(1+beta*mu)
    # sQ = -(beta*mu)/(1+beta*mu)/Delta*(etaQ*etaI**2
    #                               - (etaU*rhoV - etaV*rhoU)*etaI
    #                               + rhoQ*(etaQ*rhoQ + etaU*rhoU + etaV*rhoV))
    # sU = -(beta*mu)/(1+beta*mu)/Delta*(etaU*etaI**2
    #                               - (etaV*rhoQ - etaQ*rhoV)*etaI
    #                               + rhoU*(etaQ*rhoQ + etaU*rhoU + etaV*rhoV))
    # sV = -(beta*mu)/(1+beta*mu)/Delta*(etaV*etaI**2
    #                               + etaV*(etaQ*rhoQ + etaU*rhoU + etaV*rhoV))

    # Simplified for chi = 0 => U = 0
    Delta = (etaI**2) * (etaI**2 + rhoQ**2 + rhoV**2 - etaQ**2 - etaV**2
                       ) - (etaQ * rhoQ + etaV * rhoV)**2
    sI = (1. + (beta * mu) / Delta * etaI * (etaI**2 + rhoQ**2 + rhoV**2)) / (1 + beta * mu)
    sV = -(beta * mu) / (1 + beta * mu) / Delta * (etaV * etaI**2
                                      + etaV * (etaQ * rhoQ + etaV * rhoV))

    # Apply line scaling (if needed)
    sI = scaleLine * (sI - 1.0) + 1.0
    sV = scaleLine * sV

    return sI, sV


class localProfileAndDeriv:
    """
    Calculate local line profiles and derivatives for a single surface element.

    This class computes Zeeman-split line profiles for individual stellar
    surface elements, including numerical derivatives with respect to magnetic
    field parameters for use in Maximum Entropy optimization.

    Attributes:
        wl (ndarray): Wavelength grid for the profile
        viewAngle (float or ndarray): Viewing angle(s)
        widthGauss (float): Combined Gaussian width (local + instrumental)
        widthLorentz (float): Lorentzian width
        sI0 (ndarray): Non-magnetic Stokes I profile (for filling factors)
        I (ndarray): Disk-integrated Stokes I profile
        V (ndarray): Disk-integrated Stokes V profile
        dVsum (ndarray): Derivatives of V w.r.t. spherical harmonic coefficients
        dIcsum (ndarray): Derivatives of I w.r.t. brightness map
        dIdBsum (ndarray): Derivatives of I w.r.t. magnetic field
        dVdBright (ndarray): Derivatives of V w.r.t. brightness map
    """

    def __init__(self, lineData, numPts, wlGrid, viewAngle):
        """
        Initialize local profile calculation.

        Args:
            lineData (lineData): Line parameter object
            numPts (int): Number of wavelength points
            wlGrid (ndarray): Wavelength grid
            viewAngle (float or ndarray): Viewing angle(s)
        """
        self.wl = wlGrid
        self.viewAngle = viewAngle

        # Combine the local Gaussian and instrumental widths
        # into one Gaussian width, if necessary
        if explicitConvolution == False and lineData.instRes > 0.0:
            # The instrumental resolution is a FWHM in lambda/delta lambda (= c/dv)
            # the local Gaussian width is a velocity in sqrt(2)*sigma
            velInstRes = c / lineData.instRes * 0.6005612043932249
            widthGauss = np.sqrt(lineData.widthGauss[0]**2 + velInstRes**2)
            # Preserve the Lorentzian width relative to the local Gaussian width
            widthLorentz = lineData.widthLorentz[0] * (lineData.widthGauss[0] / widthGauss)
            # Preserve the line strength relative to the local Gaussian area
            lineStr = lineData.str[0] * (lineData.widthGauss[0] / widthGauss)
        elif explicitConvolution == False and lineData.instRes < 0.0:
            print('Warning: convolution with an instrumental profile may not be performed')
            widthGauss = lineData.widthGauss[0]
            widthLorentz = lineData.widthLorentz[0]
            lineStr = lineData.str[0]
        else:
            widthGauss = lineData.widthGauss[0]
            widthLorentz = lineData.widthLorentz[0]
            lineStr = lineData.str[0]

        self.widthGauss = widthGauss
        self.widthLorentz = widthLorentz

        # Compute a Stokes I profile for 'quiet' (non-magnetic) regions
        # This could be simplified for numerical efficiency with a modified version of UnnoProf
        if lineData.fI <= 1.0:
            B0 = np.zeros_like(self.viewAngle)
            self.sI0, sV0 = UnnoProf(self.widthGauss, self.widthLorentz, lineData,
                                     self.wl, self.viewAngle, B0, B0)
        else:
            self.sI0 = np.ones_like(self.wl)

        return

    def updateProfDeriv(self, lineData, Bmod, Btheta, dBmod_d, dBtheta_d, brightMap,
                       numPts, wlGrid, surfaceScale, calcDI, calcDV):
        """
        Calculate line profiles and update derivatives.

        Computes actual line profiles and their derivatives with respect to
        brightness map and magnetic field parameters. Uses numerical
        differentiation for magnetic field dependencies.

        Args:
            lineData (lineData): Line parameter object
            Bmod (ndarray): Magnetic field magnitude(s) in Gauss
            Btheta (ndarray): Angle(s) between LOS and B-field (radians)
            dBmod_d (ndarray): Derivatives of Bmod w.r.t. harmonic coefficients
            dBtheta_d (ndarray): Derivatives of Btheta w.r.t. harmonic coefficients
            brightMap: Brightness map object
            numPts (int): Number of wavelength points
            wlGrid (ndarray): Wavelength grid
            surfaceScale (ndarray): Surface element flux scaling factors
            calcDI (int): Flag to calculate Stokes I derivatives (0 or 1)
            calcDV (int): Flag to calculate Stokes V derivatives (0 or 1)

        Notes:
            Uses finite differencing with deltaBmod = 1e-8 and deltaBtheta = 1e-4
            for numerical derivatives. Applies chain rule to propagate derivatives
            through spherical harmonic coefficients.
        """
        # Calculate profiles using Unno-Rachkovsky solution
        sI, sV = UnnoProf(self.widthGauss, self.widthLorentz, lineData,
                         self.wl, self.viewAngle, Bmod, Btheta)

        # Local profile continuum flux scaling
        # Includes limb darkening, projected area and local brightness
        contin = surfaceScale * brightMap.bright

        # Include magnetic area filling factors (Eq. 4 in Morin et al. 2008b)
        Iunscaled = (sI * lineData.fI + self.sI0 * (1.0 - lineData.fI))
        Vunscaled = (sV * lineData.fV)

        self.Ic = np.sum(contin)  # Continuum is same for all points across the line
        invSumIc0 = 1. / self.Ic

        # Sum over surface elements and normalize by continuum
        self.I = np.sum(contin[np.newaxis, :] * Iunscaled, axis=1) * invSumIc0
        self.V = np.sum(contin[np.newaxis, :] * Vunscaled, axis=1) * invSumIc0

        # Derivative of V w.r.t. alpha, beta, gamma coefficients
        # Compute derivatives with the chain rule, with partial derivative computed below
        # For Stokes V we have:
        # V(alpha, beta, gamma) = U(Bmod, Btheta) = U(Bmod(Bvector), Btheta(Bmod(Bvector)))
        # = U(Bmod(Bvector(alpha, beta, gamma)), Btheta(Bmod(Bvector(alpha, beta, gamma))))
        # dV/dalpha = dV/dBmod dBmod/dBvector dBvector/dalpha
        #             + dV/dBtheta dBtheta/dBvector dBvector/dalpha
        # (and similarly for dV/dbeta and dV/dgamma)
        # Here dV/dBmod and dV/dBtheta are computed numerically (and dV/dchi is 0)
        # dBmod/dalpha and dBtheta/dalpha (etc) are computed in updateIntProfDeriv

        # Disk integrating (summing over disk elements) is more efficient if done here
        # The major limitation here seems to be efficiently handling memory management
        if calcDV == 1:
            # Set the parameter step sizes for numerical derivatives
            deltaBmod = 1e-8
            deltaBtheta = 1e-4
            Bmean = np.average(Bmod)
            if Bmean > 10.0:
                deltaBmod = Bmean * 1e-8

            # Derivatives of local V and I with |B|
            sIp, sVp = UnnoProf(self.widthGauss, self.widthLorentz, lineData,
                               self.wl, self.viewAngle, Bmod + deltaBmod, Btheta)
            dVdBmod = contin[np.newaxis, :] * lineData.fV * (sVp - sV) / deltaBmod
            if calcDI == 1:
                dIdBmod = contin[np.newaxis, :] * lineData.fI * (sIp - sI) / deltaBmod

            # Derivatives of local V and I with theta (between LOS and local B)
            sIp, sVp = UnnoProf(self.widthGauss, self.widthLorentz, lineData,
                               self.wl, self.viewAngle, Bmod, Btheta + deltaBtheta)
            dVdBtheta = contin[np.newaxis, :] * lineData.fV * (sVp - sV) / deltaBtheta
            if calcDI == 1:
                dIdBtheta = contin[np.newaxis, :] * lineData.fI * (sIp - sI) / deltaBtheta

            # Combine derivatives with the chain rule and sum over surface elements
            # This may be more efficient in some cases
            # e.g. if the arrays are very large, or perhaps for heavy parallel processing
            # (does more calculations to use memory more efficiently)
            self.dVsum = (np.einsum('ijl,kl->ijk', dBmod_d, dVdBmod, optimize=True)
                         + np.einsum('ijl,kl->ijk', dBtheta_d, dVdBtheta, optimize=True))
            self.dVsum *= invSumIc0  # Normalization by continuum

            if calcDI == 1:
                self.dIdBsum = (np.einsum('ijl,kl->ijk', dBmod_d, dIdBmod, optimize=True)
                               + np.einsum('ijl,kl->ijk', dBtheta_d, dIdBtheta, optimize=True))
                self.dIdBsum *= invSumIc0  # Normalization by continuum
            else:
                self.dIdBsum = 0
        else:
            self.dVsum = 0
            self.dIdBsum = 0

        # Derivative of I w.r.t. brightness for each surface element
        # Doing a bit of algebra to simplify this, we get
        if calcDI == 1:
            self.dIcsum = (surfaceScale * invSumIc0)[:, np.newaxis] * (Iunscaled.T - self.I[np.newaxis, :])
        else:
            self.dIcsum = 0

        # Brightness derivatives should impact V too
        if ((calcDI == 1) & (calcDV == 1)):
            self.dVdBright = (surfaceScale * invSumIc0)[:, np.newaxis] * (Vunscaled.T - self.V[np.newaxis, :])
        else:
            self.dVdBright = 0

    def dopplerShift(self, velShift):
        """
        Apply Doppler shift to the wavelength grid.

        Args:
            velShift (float): Velocity shift in km/s (positive = away from observer)
        """
        self.wl = self.wl + self.wl * velShift / c


class diskIntProfAndDeriv:
    """
    Disk-integrated line profiles and derivatives.

    This class handles the integration of local line profiles over the visible
    stellar disk, accounting for rotational Doppler shifts, limb/gravity darkening,
    and instrumental convolution.

    Attributes:
        wl (ndarray): Wavelength grid
        numPts (int): Number of wavelength points
        IIc (ndarray): Disk-integrated Stokes I / continuum
        VIc (ndarray): Disk-integrated Stokes V / continuum
        dVIc (ndarray): Derivatives of V w.r.t. magnetic coefficients
        dIIc (ndarray): Derivatives of I w.r.t. brightness
        dImag (ndarray): Derivatives of I w.r.t. magnetic field
        dVdBri (ndarray): Derivatives of V w.r.t. brightness
        prof (localProfileAndDeriv): Local profile calculator
    """

    def __init__(self, visibleGrid, vMagCart, dMagcart, brightMap, lData,
                velEq, wlGrid, calcDI, calcDV):
        """
        Initialize disk-integrated profile calculation.

        Args:
            visibleGrid: Stellar grid geometry object
            vMagCart (ndarray): Magnetic field vectors (Cartesian)
            dMagcart (ndarray): Derivatives of magnetic field
            brightMap: Brightness/temperature map object
            lData (lineData): Line parameter object
            velEq (float): Equatorial rotational velocity (km/s)
            wlGrid (ndarray): Wavelength grid
            calcDI (int): Calculate Stokes I derivatives flag
            calcDV (int): Calculate Stokes V derivatives flag
        """
        self.wl = wlGrid  # Use the observation's wavelength/velocity grid
        self.numPts = wlGrid.shape[0]
        self.wlStart = wlGrid[0]
        self.wlEnd = wlGrid[-1]

        self.IIc = np.zeros(self.numPts)
        self.QIc = np.zeros(self.numPts)
        self.UIc = np.zeros(self.numPts)
        self.VIc = np.zeros(self.numPts)

        # Get the rotational velocity of the cell projected
        # along the line of sight (+ve away from the observer)
        vrCell = velEq * visibleGrid.velRotProj
        # Inverse of the Doppler shift, for each surface element's wavelength grid
        self.wlCells = np.outer(self.wl, 1. / (1. + vrCell / c))

        self.prof = localProfileAndDeriv(lData, self.numPts, self.wlCells, visibleGrid.viewAngle)
        self.updateIntProfDeriv(visibleGrid, vMagCart, dMagcart, brightMap, lData, calcDI, calcDV)

    def updateIntProfDeriv(self, visibleGrid, vMagCart, dMagcart, brightMap,
                          lData, calcDI, calcDV):
        """
        Update disk-integrated profiles and derivatives.

        Args:
            visibleGrid: Stellar grid geometry object
            vMagCart (ndarray): Magnetic field vectors
            dMagcart (ndarray): Magnetic field derivatives
            brightMap: Brightness map object
            lData (lineData): Line parameter object
            calcDI (int): Calculate I derivatives flag
            calcDV (int): Calculate V derivatives flag
        """
        self.calcDI = calcDI
        self.calcDV = calcDV

        vView = visibleGrid.vViewCart

        # Calculate local magnetic quantities relative to the line-of-sight
        Bmod, Btheta, dBmod_d, dBtheta_d = self.BdBprojected(vView, vMagCart, dMagcart)

        # Find the limb darkening for this cell (or array of cells)
        limbDark = limbDarkening(lData.limbDark, visibleGrid.viewAngle)

        # Get the gravity darkening for this cell, for oblate stars
        # (returns 1 for spherical stars)
        gDark = visibleGrid.gravityDarkening(lData.gravDark)

        # Use this to include limb darkening, gravity darkening, and surface areas
        # in the local profile continuum flux scaling
        surfaceScale = limbDark * gDark * visibleGrid.projArea * visibleGrid.visible

        self.prof.updateProfDeriv(lData, Bmod, Btheta, dBmod_d, dBtheta_d, brightMap,
                                 self.numPts, self.wlCells, surfaceScale, calcDI, calcDV)

        # Sum over surface elements and normalization by continuum now done in localProfileAndDeriv
        self.IIc = self.prof.I
        self.VIc = self.prof.V
        self.dVIc = self.prof.dVsum
        self.dIIc = self.prof.dIcsum
        self.dImag = self.prof.dIdBsum
        self.dVdBri = self.prof.dVdBright

    def BdBprojected(self, vView, vMagCart, dMagCart):
        """
        Calculate projected magnetic field and derivatives.

        Computes the magnitude and angle of the magnetic field vector relative
        to the line of sight, plus derivatives with respect to spherical
        harmonic coefficients.

        Args:
            vView (ndarray): View direction vectors (Cartesian)
            vMagCart (ndarray): Magnetic field vectors (Cartesian)
            dMagCart (ndarray): Derivatives of B w.r.t. harmonic coefficients

        Returns:
            tuple: (Bmod, Btheta, dBmod_d, dBtheta_d)
                - Bmod: Magnetic field magnitude
                - Btheta: Angle between LOS and B-field
                - dBmod_d: Derivative of Bmod w.r.t. coefficients
                - dBtheta_d: Derivative of Btheta w.r.t. coefficients
        """
        # Get the line of sight component of B: |B|cos(theta),
        # where theta is the angle between B and the direction of propagation
        projBlos = np.einsum('ij,ij->j', vView, vMagCart)  # Fancy row-wise dot product
        Bmod = np.linalg.norm(vMagCart, axis=0)
        BmodAprx = Bmod[:]  # Protect against division by 0 in cosTheta below
        BmodAprx[Bmod == 0.0] = 1e-10
        cosTheta = projBlos / BmodAprx
        Btheta = np.arccos(cosTheta)

        if self.calcDV == 1:
            # Order of indices in dMagCart is: x-y-z, alpha-beta-gamma, spherical harmonic, surface element
            # The derivative values are all complex, to account for complex alpha-beta-gamma

            # Derivative of the line of sight B w.r.t. alpha, beta, gamma, for each surface element
            # Use einsum for a row-wise dot product
            dBlos_d = np.einsum('il,ijkl->jkl', vView, dMagCart, optimize=True)

            # Derivative of |B| w.r.t. alpha, beta, gamma, for each surface element
            # Since: |B| = sqrt(Bx**2 + By**2 + Bz**2)
            # then: d|B|/dAlpha = (dBx/dAlpha Bx + dBy/dAlpha By + dBz/dAlpha Bz)/|B|
            # and we can use a dot product to make the calculation easy
            dBmod_d = np.einsum('il,ijkl->jkl', vMagCart, dMagCart, optimize=True) / BmodAprx

            # Derivative of theta (angle between LOS and B) w.r.t. magnetic coefficients
            # Calculated using the above two quantities since:
            # theta = arccos(cosTheta) = arccos(B_los/|B|)
            # dtheta/dAlpha = -1/sqrt(1-(cosTheta)**2) * d(cosTheta)/dAlpha
            # = -1/sqrt(1-(B_los/|B|)**2) (dB_los/dAlpha / |B| - d|B|/dAlpha B_los/|B|**2)
            # Simplified with faster order of operations:
            dBtheta_d = (projBlos * dBmod_d - Bmod * dBlos_d) / (
                        BmodAprx**2 * np.sqrt(1.0 - cosTheta**2))
        else:
            dBlos_d = dBmod_d = dBtheta_d = 0

        return Bmod, Btheta, dBmod_d, dBtheta_d

    def convolveIGnumpy(self, fwhm):
        """
        Convolve spectrum with Gaussian instrumental profile.

        Assumes the spectrum is on an evenly spaced grid. Uses numpy convolution
        for speed (faster than scipy.signal.fftconvolve for small spectra).

        Args:
            fwhm (float): Instrumental resolution R (λ/Δλ FWHM)

        Notes:
            - Skips convolution if FWHM < pixel size
            - Pads arrays by repeating edge values to avoid boundary errors
            - Also convolves derivatives if calcDI or calcDV are enabled
        """
        # If the convolution with an instrumental profile is incorporated
        # into the local line profile widths, no calculations are needed
        if explicitConvolution == False:
            return

        wlCenter = (self.wlStart + self.wlEnd) / 2.
        wlGstep = (self.wlEnd - self.wlStart) / (self.numPts - 1)
        fwhmWl = wlCenter / fwhm
        wlStartG = -3. * fwhmWl
        wlEndG = 3. * fwhmWl
        numPtsG = 2 * int(wlEndG / wlGstep) + 1

        # If resolution is high enough this will just introduce errors, so skip it
        if (fwhmWl < wlGstep):
            return

        # Check if there is an uneven spacing in wavelength grid
        # (probably uneven pixel sizes in the LSD profiles)
        flagUneven = False
        steps = self.wl[1:-1] - self.wl[0:-2]
        if not np.allclose(steps, wlGstep, rtol=1e-3):
            flagUneven = True
            print('Error: uneven spacing in wavelength pixels. '
                  + 'Convolution with the instrumental profile may produce errors.')

        # Generate the Gaussian instrumental profile, normalized to unity
        wlG = np.linspace(wlStartG, wlEndG, numPtsG)
        profG = (0.939437 / fwhmWl) * np.exp(-2.772589 * ((wlG / fwhmWl)**2))
        norm = np.sum(profG)
        profG = profG / norm

        # Pad the arrays by repeating the first and last points an extra numPtsG//2 times
        # on either end. Otherwise the convolution routine will automatically pad
        # the arrays with 0, or it will reject numPtsG//2 points on either end
        tmpI = np.append(self.IIc, np.repeat(self.IIc[self.numPts - 1], numPtsG // 2))
        tmpI = np.insert(tmpI, 0, np.repeat(self.IIc[0], numPtsG // 2))
        tmpQ = np.append(self.QIc, np.repeat(self.QIc[self.numPts - 1], numPtsG // 2))
        tmpQ = np.insert(tmpQ, 0, np.repeat(self.QIc[0], numPtsG // 2))
        tmpU = np.append(self.UIc, np.repeat(self.UIc[self.numPts - 1], numPtsG // 2))
        tmpU = np.insert(tmpU, 0, np.repeat(self.UIc[0], numPtsG // 2))
        tmpV = np.append(self.VIc, np.repeat(self.VIc[self.numPts - 1], numPtsG // 2))
        tmpV = np.insert(tmpV, 0, np.repeat(self.VIc[0], numPtsG // 2))

        # Perform a discrete convolution
        # scipy.signal.fftconvolve is actually a bit slower here,
        # since the arrays involved are small
        # (An FFT convolution would be better for large spectra)
        convI = np.convolve(tmpI, profG, mode='valid')
        convQ = np.convolve(tmpQ, profG, mode='valid')
        convU = np.convolve(tmpU, profG, mode='valid')
        convV = np.convolve(tmpV, profG, mode='valid')

        self.IIc = convI
        self.QIc = convQ
        self.UIc = convU
        self.VIc = convV

        # If requested, do the convolution for the Stokes I derivatives w.r.t. brightness map
        if (self.calcDI == 1):
            numPtsPad = numPtsG // 2
            tmpdIHead = np.tile(self.dIIc[:, 0:1], (1, numPtsPad))
            tmpdIFoot = np.tile(self.dIIc[:, self.numPts - 1:self.numPts], (1, numPtsPad))
            tmpdI = np.concatenate((tmpdIHead, self.dIIc, tmpdIFoot), axis=1)

            # The np.convolve routine requires 1D arrays
            # For speed, flatten the input dIIc (tmpdI) array, then do the convolution all at once
            # rather than iterating over the numSurfaceElements axis of the array
            # Since the array has been padded by numPtsG//2 points on either end,
            # the convolution won't blur adjacent columns of the array together
            tmpFlatdX = np.ravel(tmpdI)
            convdI = np.convolve(tmpFlatdX, profG, mode='same')
            self.dIIc = np.reshape(convdI, tmpdI.shape)[:, numPtsPad:-numPtsPad]

        # If requested, do the convolution for Stokes V derivatives w.r.t. magnetic coefficients
        if (self.calcDV == 1):
            numPtsPad = numPtsG // 2
            tmpdVHead = np.tile(self.dVIc[:, :, 0:1], (1, 1, numPtsPad))
            tmpdVFoot = np.tile(self.dVIc[:, :, self.numPts - 1:self.numPts], (1, 1, numPtsPad))
            tmpdV = np.concatenate((tmpdVHead, self.dVIc, tmpdVFoot), axis=2)

            # The np.convolve routine requires 1D arrays
            tmpFlatdX = np.ravel(tmpdV)
            flatConvdV = np.convolve(tmpFlatdX, profG, mode='same')
            self.dVIc = np.reshape(flatConvdV, tmpdV.shape)[:, :, numPtsPad:-numPtsPad]

        # If requested, do the convolution for Stokes I derivatives w.r.t. magnetic coefficients
        if ((self.calcDI == 1) & (self.calcDV == 1)):
            numPtsPad = numPtsG // 2
            tmpdIHead = np.tile(self.dImag[:, :, 0:1], (1, 1, numPtsPad))
            tmpdIFoot = np.tile(self.dImag[:, :, self.numPts - 1:self.numPts], (1, 1, numPtsPad))
            tmpdI = np.concatenate((tmpdIHead, self.dImag, tmpdIFoot), axis=2)

            # The np.convolve routine requires 1D arrays
            tmpFlatdX = np.ravel(tmpdI)
            flatConvdI = np.convolve(tmpFlatdX, profG, mode='same')
            self.dImag = np.reshape(flatConvdI, tmpdI.shape)[:, :, numPtsPad:-numPtsPad]

        # If fitting I and V, and needing derivatives of V w.r.t. brightness pixels
        if ((self.calcDI == 1) & (self.calcDV == 1)):
            numPtsPad = numPtsG // 2
            tmpdVHead = np.tile(self.dVdBri[:, 0:1], (1, numPtsPad))
            tmpdVFoot = np.tile(self.dVdBri[:, self.numPts - 1:self.numPts], (1, numPtsPad))
            tmpdV = np.concatenate((tmpdVHead, self.dVdBri, tmpdVFoot), axis=1)

            # The np.convolve routine requires 1D arrays
            tmpFlatdX = np.ravel(tmpdV)
            flatConvdV = np.convolve(tmpFlatdX, profG, mode='same')
            self.dVdBri = np.reshape(flatConvdV, tmpdV.shape)[:, numPtsPad:-numPtsPad]

        return


def getAllProfDiriv(par, listGridView, vecMagCart, dMagcart0, briMap, lineData, wlSynSet):
    """
    Calculate line profiles and derivatives for each observed phase.

    Returns the results as a list. Intended for initialization and setup.

    Args:
        par: Parameter object with observation settings
        listGridView (list): List of visible grid geometries for each phase
        vecMagCart (ndarray): Magnetic field vectors
        dMagcart0 (ndarray): Magnetic field derivatives
        briMap: Brightness map object
        lineData (lineData): Line parameter object
        wlSynSet (list): Wavelength grids for each phase

    Returns:
        list: List of diskIntProfAndDeriv objects for each observation
    """
    nObs = 0
    setSynSpec = []
    for phase in par.cycleList:
        spec = diskIntProfAndDeriv(listGridView[nObs], vecMagCart, dMagcart0, briMap,
                                   lineData, par.velEq, wlSynSet[nObs], 0, par.calcDV)
        spec.convolveIGnumpy(par.instrumentRes)
        setSynSpec += [spec]
        nObs += 1

    return setSynSpec


def calcSynEW(spec):
    """
    Calculate equivalent width for a synthetic Stokes I profile.

    Args:
        spec: Spectrum object with IIc and wl attributes

    Returns:
        float: Approximate equivalent width
    """
    # Vectorized implementation (replaces explicit loop)
    wl_diffs = np.diff(spec.wl)
    equivWidApprox = np.sum((1. - spec.IIc[:-1]) * wl_diffs)
    # Add final point contribution using last wavelength step
    equivWidApprox += (1. - spec.IIc[-1]) * wl_diffs[-1]
    return equivWidApprox
