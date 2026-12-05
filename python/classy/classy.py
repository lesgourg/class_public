"""
.. module:: classy
    :synopsis: New python wrapper around CLASS
.. moduleauthor:: Fynn Janssen <fynn.janssen@rwth-aachen.de>
.. moduleauthor:: Benjamin Audren <benjamin.audren@epfl.ch>
.. moduleauthor:: Julien Lesgourgues <lesgourg@physik.rwth-aachen.de>

This module, classy, defines a class called Class,
used to run and extract CLASS results.
CLASS is a cosmological theory code described at https://class-code.net
The classy documentation can be found at https://class-code.readthedocs.io
Copyright (C) 2026  Julien Lesgourgues, Thomas Tram, Nils Schoeneberg
"""

############################################################################################
#                    THIS IS THE *NEW* PYTHON WRAPPER OF CLASS                             #
#                                                                                          #
# It was created in 2026, released in v3.4.5, and maintained since then.                   #
#                                                                                          #
# Before that, the code was using the wrapper python/classy.pyx                            #
# The new wrapper is fully compatible with the old one. It includes all the functions      #
# of the old wrapper with the same syntax.                                                 #
#                                                                                          #
# The old wrapper can still be used by editing setup.py, changing the commented line       #
# at the beginning, and re-building classy with 'pip3 install .'                           #
# After the build, both the old and new wrapper provide a python module called 'classy'.   #
#                                                                                          #
# The documentation can be found at https://class-code.readthedocs.io                      #
#                                                                                          #
# Main difference between the old/new wrapper approaches:                                  #
# - Old approach: the old wrapper python/classy.pyx used Cython and directly called a few  #
#   selected functions in the C code.                                                      #
# - New approach: each time classy is built, setup.py calls a script that parses all       #
#   external functions in the C code and converts them to python using Cython. The Cython  #
#   version of the C function can be seen in the semi-automatically-generated file         #
#   python/classy/classy_auto.pyx. The new module python/classy/classy.py is in plain      #
#   python, because it calls these already-translated functions.                           #
#                                                                                          #
# With the old wrapper, only the functions defined in python/classy.pyx were available.    #
# With the new wrapper, in addition, all external CLASS functions are exposed to the user. #
# External CLASS functions are defined by the generating script as all functions in        #
# a C module xxx located before xxx_init() in the file source/xxx.cc                       #
#                                                                                          #
# The old wrapper was initially written and developped by Benjamin Audren,                 #
# under the precious guidance of Karim Benabed and some supervision from JL.               #
# It was further developped by the main CLASS authors, JL, Thomas Tram, Nils Schoeneberg,  #
# with additional contributions from many folks from the CLASS community.                  #
# Starting from there, the new logic, the automatic wrapper generator and the adaptation   #
# of classy.py were conceived and implemented by Fynn Janssen.                             #
############################################################################################

from math import exp,log
import warnings
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.interpolate import UnivariateSpline
from scipy.interpolate import interp1d


from .classy_auto import Class_auto, CallableFloat, PHYSICAL_CONSTANTS
# The exceptions CosmoError, CosmoSevereError, CosmoComputationError have already
# been defined in the automatically generated classy_auto (as specified in
# classy_basics.pyx). We just need to import them here.
from .classy_auto import CosmoError, CosmoSevereError, CosmoComputationError

# Physical constants of CLASS (include/common.h), used by the unit conversions below
_c_ = PHYSICAL_CONSTANTS["_c_"]
_G_ = PHYSICAL_CONSTANTS["_G_"]
_Mpc_over_m_ = PHYSICAL_CONSTANTS["_Mpc_over_m_"]
_eV_ = PHYSICAL_CONSTANTS["_eV_"]


def _warn_deprecated(message):
    """
    Warn that a classy function is deprecated. Python shows a FutureWarning by default,
    once for each line of the calling code (a DeprecationWarning is hidden by default
    unless the call comes from __main__).
    """
    warnings.warn(message, FutureWarning, stacklevel=3)

class Class(Class_auto):
    def __init__(self, default=False):
        # 'default' is already consumed by Class_auto.__cinit__ (called automatically at
        # object construction, before __init__): it only needs to be accepted here so that
        # Class(default=True), as in the old wrapper, does not raise a TypeError.
        super().__init__()

    def which_wrapper(self):
        """Print a message identifying which wrapper this classy is built on."""
        print("This classy is based on the new, semi-auto-generated wrapper defined in python/classy/classy.py")

    @property
    def Omega_nu(self):
        """Return the fractional non-relativistic matter density today"""
        return CallableFloat(self.ba.Omega0_ncdm_tot)

    @property
    def Omega_m(self):
        """Return the fractional non-relativistic matter density today"""
        return CallableFloat(self.ba.Omega0_m)

    @property
    def Omega_r(self):
        """Return the fractional radiation density today"""
        return CallableFloat(self.ba.Omega0_r)

    @property
    def Omega_Lambda(self):
        """Return the effective fractional contribution of the cosmological constant to the density today"""
        return CallableFloat(self.ba.Omega0_lambda)

    @property
    def Omega_g(self):
        """Return the fractional photon density today"""
        return CallableFloat(self.ba.Omega0_g)

    @property
    def Omega_b(self):
        """Return the fractional baryon density today"""
        return CallableFloat(self.ba.Omega0_b)

    @property
    def omega_b(self):
        """Return the reduced fractional baryon density today"""
        return CallableFloat(self.ba.Omega0_b * self.ba.h * self.ba.h)

    @property
    def Omega_k(self):
        """Return the effective fractional contribution of curvature to the density today"""
        return CallableFloat(self.ba.Omega0_k)

    @property
    def Omega_cdm(self):
        """Return the fractional cold dark matter density today"""
        return CallableFloat(self.ba.Omega0_cdm)

    @property
    def Omega_fld(self):
        """Return the fractional fluid density today"""
        return CallableFloat(self.ba.Omega0_fld)

    @property
    def H0(self):
        """Return the Hubble constant today in units of km/s/Mpc"""
        return CallableFloat(self.ba.H0)

    @property
    def h(self):
        """Return the reduced Hubble constant today (=H0 in units of 100km/s/Mpc)"""
        return CallableFloat(self.ba.h)

    @property
    def age(self):
        """Return the age of the universe in Gigayears"""
        self.compute(["background"])
        return CallableFloat(self.ba.age)

    @property
    def z_eq(self):
        """Return the redshift of the time of equality between radiation and matter (dimensionless)"""
        self.compute(["background"])
        return CallableFloat(1./self.ba.a_eq-1.)

    @property
    def k_eq(self):
        """Return the wavenumber such that k=aH at the time of equality between radiation and matter (units of 1/Mpc)"""
        self.compute(["background"])
        return CallableFloat(self.ba.a_eq*self.ba.H_eq)

    @property
    def Neff(self):
        """Return the effective neutrino number N_eff (dimensionless) which parametrizes the density of radiation in the early universe, before non-cold dark matter particles become non-relativistic. Should be 3.044 in the standard model."""
        self.compute(["background"])
        return CallableFloat(self.ba.Neff)

    @property
    def T_cmb(self):
        """Return the photon temperature T_cmb (units of K) evaluated at z=0"""
        return CallableFloat(self.ba.T_cmb)

    @property
    def tau_reio(self):
        """Return the optical depth of reionization, which is the
        average number of re-scatterings any single CMB photon
        is subject to during re-ionization."""
        self.compute(["thermodynamics"])
        return CallableFloat(self.th.tau_reio)

    @property
    def z_reio(self):
        """Return the reionization redshift (dimensionless). This
        redshift is a free parameter in the analytic form assummed for
        the free electron fraction x_e(z). It is either passed by the
        user, or adjusted by CLASS using a shooting method in order to
        match a required value of the reionization optical depth."""
        self.compute(["thermodynamics"])
        return CallableFloat(self.th.z_reio)

    @property
    def rs_drag(self):
        """Return the comoving sound horizon (units of Mpc) at baryon
        drag time. CLASS defines this time as the time when the baryon
        optical depth crosses 1. This baryon optical depth is obtained
        by integrating the Thomson scattering rate of baryons, that
        is, the Thomson scattering rate of photons rescaled by 1/R,
        where R = 3 rho_b / 4 rho_gamma."""
        self.compute(["thermodynamics"])
        return CallableFloat(self.th.rs_d)

    @property
    def theta_s_100(self):
        """Return the angular scale of the sound horizon at recombination
        multiplied by 100 (in radians, that is, dimensionless). The
        function uses theta_s = d_s(z_rec)/d_a(t_rec) =
        r_s(z_rec)/r_a(z_rec), where the d are physical distances and
        the r are comoving distances. CLASS defines recombination as
        the time at which the photon visibility function reaches its maximum."""
        self.compute(["thermodynamics"])
        return CallableFloat(100.*self.th.rs_rec/self.th.da_rec/(1.+self.th.z_rec))

    @property
    def theta_star_100(self):
        """Return the angular scale of the sound horizon at photon
        decoupling multiplied by 100 (in radian, that is,
        dimensionless). The function uses theta_s =
        d_s(z_star)/d_a(t_star) = r_s(z_star)/r_a(z_star), where the d
        are physical distances and the r are comoving distances. CLASS
        defines decoupling as the time at which the photon optical
        depth crosses one."""
        self.compute(["thermodynamics"])
        return CallableFloat(100.*self.th.rs_star/self.th.da_star/(1.+self.th.z_star))

    @property
    def n_s(self):
        """Return the scalar tilt n_s (dimensionless) of the primordial scalar spectrum"""
        return CallableFloat(self.pm.n_s)

    @property
    def sigma8(self):
        """Return sigma8 (dimensionless), the root mean square (rms) of the relative density fluctuation of
        total matter in spheres of radius R= 8 h/Mpc at z=0.
        To compute this, one needs that the 'ouput' field contains at least 'mPk'."""
        self.compute(["fourier"])
        R = 8./self.ba.h
        z = 0
        if (self.pt.has_pk_matter == False):
            raise CosmoSevereError("No power spectrum computed. In order to get sigma8, you must add mPk to the list of outputs.")

        return CallableFloat(self.fo.fourier_sigmas_at_z(R, z, self.fo.index_pk_m, self.fo.out_sigma))

    @property
    def sigma8_cb(self):
        """Return sigma8_cb (dimensionless), the root mean square (rms) of the relative density fluctuation of
        CDM+baryons in spheres of radius R= 8 h/Mpc at z=0
        To compute this, one needs that the 'ouput' field contains at least 'mPk'."""
        self.compute(["fourier"])
        R = 8./self.ba.h
        z = 0
        if (self.pt.has_pk_matter == False):
            raise CosmoSevereError("No power spectrum computed. In order to get sigma8_cb, you must add mPk to the list of outputs.")

        return CallableFloat(self.fo.fourier_sigmas_at_z(R, z, self.fo.index_pk_cb, self.fo.out_sigma))

    @property
    def S8(self):
        """Return S8 = sigma8*(Omega_m/0.3)^0.5 (dimensionless), the root mean square (rms) of the relative density fluctuation of
        total matter in spheres of radius R= 8 h/Mpc at z=0 multiplied by (Omega_m/0.3)^0.5"""
        return CallableFloat(self.sigma8()*np.sqrt(self.Omega_m()/0.3))

    @property
    def nonlinear_method(self):
      """Return which method is being used to compute non-linear corrections (as an integer, see the corresponding enum in the C code to check for the correspondence."""
      return CallableFloat(self.fo.method)

    # Unit conversion properties
    @property
    def density_factor(self):
        """Returns the factor to convert from the CLASS units of density, (8piG/3c^2 rho) in Mpc^-2,
        to the actual density rho in kg/m^3 (SI units)"""
        return 3*_c_*_c_/(8*np.pi*_G_)/(_Mpc_over_m_*_Mpc_over_m_)

    @property
    def Mpc_to_m(self):
        """Returns the factor to convert from Megaparsecs (Mpc) to meters (m)
        (factor defined internally in CLASS)"""
        return _Mpc_over_m_

    @property
    def kg_to_eV(self):
        """Returns the factor to convert from kilograms (kg) to electron-volts (eV) when using natural units (inferred from factors defined internally in CLASS)"""
        return _c_*_c_/_eV_

    @property
    def c(self):
        """Returns the speed of light in m/s (factor defined internally in CLASS)"""
        return _c_

    @property
    def kgm3_to_eVMpc3(self):
        """Returns the factor to convert from kilograms per meter cube (kg/m^3) to electron-volts per Megaparsec cube (eV/Mpc^3) when using natural units"""
        return self.kg_to_eV*self.Mpc_to_m**3

    @property
    def kg_to_Msol(self):
        """Returns the factor to convert from kilograms to solar masses"""
        return 1/(2.0e30)

    @property
    def kgm3_to_MsolMpc3(self):
        """Returns the factor to convert from kilograms per meter cube (kg/m^3) to solar mass per Megaparsec cube (Msol/Mpc^3)"""
        return self.kg_to_Msol*self.Mpc_to_m**3

    def raw_cl(self, lmax=-1, nofail=False):
        """
        Unlensed CMB spectra

        Return a dictionary of the unlensed CMB spectra C_l for all modes requested in the 'output' field
        (temperature, polarisation, lensing potential, cross-correlations...)
        This function requires that the 'ouput' field contains at least on of 'tCl', 'pCl', 'lCl'.
        The returned C_l's are all dimensionless.

        If lmax is not passed (default), the spectra are returned up to the maximum multipole that was set through input parameters.
        If lmax is passed, the code first checks whether it is smaller or equal to the maximum multipole that was set through input parameters.
        If it is smaller or equal, the spectra are returned up to lmax.
        If it is larger and nofail=False (default), the function raises an error.
        If it is larger and nofail=True, the function asks CLASS to recompute the Cl's up to lmax, and return the result up to lmax.

        Parameters
        ----------
        lmax : int, optional
            Define the maximum l for which the C_l will be returned (inclusively).

        nofail: bool, optional
            Even if lmax is larger than expected from the user input, check and enforce the computation of the C_l in the harmonic module up to lmax.

        Returns
        -------
        cl : dict
            Dictionary that contains the unlensed power spectrum for each auto-correlation and cross-correlation spectrum,
            as well the corresponding mutipoles l. The keys of the dictionary are: 'ell' for the multipoles,
            and 'tt', 'ee', 'te', 'bb', 'pp', 'tp' for each spectrum type.
        """
        self.compute(["harmonic"])

        # Define a list of integers, refering to the flags and indices of each
        # possible output Cl. It allows for a clear and concise way of looping
        # over them, checking if they are defined or not.
        has_flags = [
            (self.hr.has_tt, self.hr.index_ct_tt, 'tt'),
            (self.hr.has_ee, self.hr.index_ct_ee, 'ee'),
            (self.hr.has_te, self.hr.index_ct_te, 'te'),
            (self.hr.has_bb, self.hr.index_ct_bb, 'bb'),
            (self.hr.has_pp, self.hr.index_ct_pp, 'pp'),
            (self.hr.has_tp, self.hr.index_ct_tp, 'tp'),]

        spectra = []
        for flag, index, name in has_flags:

            if flag:
                spectra.append(name)

        # We need to be able to gracefully exit BEFORE allocating things (!)
        if not spectra:
            raise CosmoSevereError("No Cl computed")


        # We need to be able to gracefully exit BEFORE allocating things (!)
        lmaxR = self.hr.l_max_tot
        if lmax == -1:
            lmax = lmaxR
        if lmax > lmaxR:
            if nofail:
                self._pars_check("l_max_scalars",lmax)
                self.compute(["lensing"])
            else:
                raise CosmoSevereError("Can only compute up to lmax=%d"%lmaxR)


        # Initialise all the needed Cls arrays
        cl = {}
        for elem in spectra:
            cl[elem] = np.zeros(lmax+1, dtype=np.double)


        # Recover the C_l from CLASS for all ell at once
        table = self.hr.harmonic_cl_table(lmax).reshape(lmax + 1, self.hr.ct_size)
        for flag, index, name in has_flags:
            if name in spectra:
                cl[name][2:] = table[2:, index]
        cl['ell'] = np.arange(lmax+1)
        return cl

    def lensed_cl(self, lmax=-1, nofail=False):
        """
        Lensed CMB spectra

        Return a dictionary of the lensed CMB spectra C_l for all modes requested in the 'output' field
        (temperature, polarisation, lensing potential, cross-correlations...)
        This function requires that the 'ouput' field contains at least one of 'tCl', 'pCl', 'lCl', and that 'lensing' is set to 'yes'.
        The returned spectra are all dimensionless.

        If lmax is not passed (default), the spectra are returned up to the maximum multipole that was set through input parameters.
        If lmax is passed, the code first checks whether it is smaller or equal to the maximum multipole that was set through input parameters.
        If it is smaller or equal, the spectra are returned up to lmax.
        If it is larger and nofail=False (default), the function raises an error.
        If it is larger and nofail=True, the functiona asks CLASS to recompute the Cl's up to lmax, and return the result up to lmax.

        Parameters
        ----------
        lmax : int, optional
            Define the maximum l for which the C_l will be returned (inclusively).

        nofail: bool, optional
            Even if lmax is larger than expected from the user input, check and enforce the computation of the C_l in the lensing module up to lmax.

        Returns
        -------
        cl : dict
            Dictionary that contains the lensed power spectrum for each auto-correlation and cross-correlation spectrum,
            as well the corresponding mutipoles l. The keys of the dictionary are: 'ell' for the multipoles,
            and 'tt', 'ee', 'te', 'bb', 'pp', 'tp' for each spectrum type.
        """
        self.compute(["lensing"])

        # Define a list of integers, refering to the flags and indices of each
        # possible output Cl. It allows for a clear and concise way of looping
        # over them, checking if they are defined or not.
        has_flags = [
            (self.le.has_tt, self.le.index_lt_tt, 'tt'),
            (self.le.has_ee, self.le.index_lt_ee, 'ee'),
            (self.le.has_te, self.le.index_lt_te, 'te'),
            (self.le.has_bb, self.le.index_lt_bb, 'bb'),
            (self.le.has_pp, self.le.index_lt_pp, 'pp'),
            (self.le.has_tp, self.le.index_lt_tp, 'tp'),]

        spectra = []
        for flag, index, name in has_flags:
            if flag:
                spectra.append(name)

        # We need to be able to gracefully exit BEFORE allocating things (!)
        if not spectra:
            raise CosmoSevereError("No lensed Cl computed")

        # We need to be able to gracefully exit BEFORE allocating things (!)
        lmaxR = self.le.l_lensed_max
        if lmax == -1:
            lmax = lmaxR
        if lmax > lmaxR:
            if nofail:
                self._pars_check("l_max_scalars",lmax)
                self.compute(["lensing"])
            else:
                raise CosmoSevereError("Can only compute up to lmax=%d"%lmaxR)

        cl = {}
        success = True
        # Simple Cls, for temperature and polarisation, are not so big in size
        for elem in spectra:
            cl[elem] = np.zeros(lmax+1, dtype=np.double)

        table = self.le.lensing_cl_table(lmax).reshape(lmax + 1, self.le.lt_size)
        for flag, index, name in has_flags:
            if name in spectra:
                cl[name][2:] = table[2:, index]
        cl['ell'] = np.arange(lmax+1)


        return cl

    def density_cl(self, lmax=-1, nofail=False):
        """
        C_l spectra of density and lensing

        Return a dictionary of the spectra C_l of large scale
        structure observables, that is, density (e.g. from galaxy number count)
        and lensing potential (related to cosmic shear), for all the
        reshift bins defined by the user in input. If CMB temperature
        was also requested, this function also returns the
        density-temperature and lensing-temperature cross-correlation
        spectra.
        This function requires that the 'ouput' field contains at least one of 'dCl', 'sCl'.
        The returned spectra are all dimensionless.

        If lmax is not passed (default), the spectra are returned up to the maximum multipole that was set through input parameters.
        If lmax is passed, the code first checks whether it is smaller or equal to the maximum multipole that was set through input parameters.
        If it is smaller or equal, the spectra are returned up to lmax.
        If it is larger and nofail=False (default), the function raises an error.
        If it is larger and nofail=True, the functiona asks CLASS to recompute the Cl's up to lmax, and return the result up to lmax.

        Parameters
        ----------
        lmax : int, optional
            Define the maximum l for which the C_l will be returned (inclusively).

        nofail: bool, optional
            Even if lmax is larger than expected from the user input, check and enforce the computation of the C_l in the lensing module up to lmax.

        Returns
        -------
        cl : dict
            Dictionary that contains the power spectrum for each auto-correlation and cross-correlation spectrum,
            as well the corresponding mutipoles l. The keys of the dictionary are: 'ell' for the multipoles,
            and 'dens', 'td', 'll', 'dl', 'tl', where 'd' means density, 'l' means lensing, and 't' means temperature.
        """
        self.compute(["harmonic"])

        lmaxR = self.pt.l_lss_max
        has_flags = [
            (self.hr.has_dd, self.hr.index_ct_dd, 'dd'),
            (self.hr.has_td, self.hr.index_ct_td, 'td'),
            (self.hr.has_ll, self.hr.index_ct_ll, 'll'),
            (self.hr.has_dl, self.hr.index_ct_dl, 'dl'),
            (self.hr.has_tl, self.hr.index_ct_tl, 'tl')]
        spectra = []

        for flag, index, name in has_flags:
            if flag:
                spectra.append(name)
                l_max_flag = self.hr.l_max_ct[self.hr.index_md_scalars][index]
                if l_max_flag < lmax and lmax > 0:
                    raise CosmoSevereError(
                        "the %s spectrum was computed until l=%i " % (
                            name.upper(), l_max_flag) +
                        "but you asked a l=%i" % lmax)

        # We need to be able to gracefully exit BEFORE allocating things (!)
        if not spectra:
            raise CosmoSevereError("No density Cl computed")

        # We need to be able to gracefully exit BEFORE allocating things (!)
        if lmax == -1:
            lmax = lmaxR
        if lmax > lmaxR:
            if nofail:
                self._pars_check("l_max_lss",lmax)
                self._pars_check("output",'nCl')
                self.compute()
            else:
                raise CosmoSevereError("Can only compute up to lmax=%d"%lmaxR)

        cl = {}

        # For density Cls, we compute the names for each combination, which will also correspond to the size
        names = {'dd':[],'ll':[],'dl':[]}
        for index_d1 in range(self.hr.d_size):
            for index_d2 in range(index_d1, min(index_d1+self.hr.non_diag+1, self.hr.d_size)):
                names['dd'].append("dens[%d]-dens[%d]"%(index_d1+1, index_d2+1))
                names['ll'].append("lens[%d]-lens[%d]"%(index_d1+1, index_d2+1))
            for index_d2 in range(max(index_d1-self.hr.non_diag,0), min(index_d1+self.hr.non_diag+1, self.hr.d_size)):
                names['dl'].append("dens[%d]-lens[%d]"%(index_d1+1, index_d2+1))

        for elem in names:
            if elem in spectra:
                cl[elem] = {}
                for name in names[elem]:
                    cl[elem][name] = np.zeros(lmax+1, dtype=np.double)

        for elem in ['td', 'tl']:
            if elem in spectra:
                cl[elem] = np.zeros(lmax+1, dtype=np.double)

        table = self.hr.harmonic_cl_table(lmax).reshape(lmax + 1, self.hr.ct_size)
        if 'dd' in spectra:
            for index, name in enumerate(names['dd']):
                cl['dd'][name][2:] = table[2:, self.hr.index_ct_dd+index]
        if 'll' in spectra:
            for index, name in enumerate(names['ll']):
                cl['ll'][name][2:] = table[2:, self.hr.index_ct_ll+index]
        if 'dl' in spectra:
            for index, name in enumerate(names['dl']):
                cl['dl'][name][2:] = table[2:, self.hr.index_ct_dl+index]
        if 'td' in spectra:
            cl['td'][2:] = table[2:, self.hr.index_ct_td]
        if 'tl' in spectra:
            cl['tl'][2:] = table[2:, self.hr.index_ct_tl]
        cl['ell'] = np.arange(lmax+1)

        return cl

    def z_of_r(self, z):
        """
        Return the comoving radius r(z) and the derivative dz/dr.

        Return the comoving radius r(z) (in units of Mpc) of an object
        seen at redshift z (dimensionless), as well and the derivative
        dz/dr (in units of 1/Mpc). The name of the function is
        misleading, it should be r_of_z. This naming inconsistency
        propagated until now and could be fixed at some point. The
        function accepts single entries or arrays of z values.

        Parameters
        ----------
        z : float array
            Redshift

        Returns
        -------
        float array
            Comoving radius

        real array
            Derivative dz/dr
        """
        self.compute(["background"])

        zarr = np.atleast_1d(z).astype(np.float64)

        r = np.zeros(len(zarr),'float64')
        dzdr = np.zeros(len(zarr),'float64')

        for i, redshift in enumerate(zarr):
            last_index, array_pvecback = self.ba.background_at_z(redshift, self.ba.long_info, self.ba.inter_normal)

            # store r
            r[i] = array_pvecback[self.ba.index_bg_conf_distance]
            # store dz/dr = H
            dzdr[i] = array_pvecback[self.ba.index_bg_H]

        return (r[0], dzdr[0]) if np.isscalar(z) else (r,dzdr)

    def luminosity_distance(self, z):
        """
        Return the luminosity_distance d_L(z)

        Return the luminosity distance d_L(z) in units of Mpc.
        The function accepts single entries or arrays of z values.

        Parameters
        ----------
        z : float array
            Redshift

        Returns
        -------
        float array
            Luminosity distance
        """
        self.compute(["background"])

        zarr = np.atleast_1d(z).astype(np.float64)

        lum_distance = np.empty_like(zarr)

        for i, redshift in enumerate(zarr):
            last_index, array_pvecback = self.ba.background_at_z(redshift, self.ba.long_info, self.ba.inter_normal)
            lum_distance[i] = array_pvecback[self.ba.index_bg_lum_distance]

        return (lum_distance[0] if np.isscalar(z) else lum_distance)

    def pk(self, k, z):
        """
        Return the total matter power spectrum P_m(k,z)

        Return the total matter power spectrum P_m(k,z) (in Mpc**3) for a given k (in
        1/Mpc) and z. The function returns the linear power spectrum
        if the user sets 'non_linear' to 'no', and the non-linear
        power spectrum otherwise.
        This function requires that the 'ouput' field contains at least 'mPk'.

        Parameters
        ----------
        k : float
            Wavenumber
        z : float
            Redshift

        Returns
        -------
        pk : float
            Total matter power spectrum
        """
        self.compute(["fourier"])

        if (self.pt.has_pk_matter == False):
            raise CosmoSevereError("No power spectrum computed. You must add mPk to the list of outputs.")

        _warn_deprecated("pk is deprecated and will be removed in the future. Instead, call get_pk_all(k, z, pk_outputs, cdmbar) with pk_outputs='linear' or 'nonlinear', and cdmbar = False.")

        # nonlinear=True (legacy argument of get_pk_all) reproduces this function's old behaviour:
        # non-linear spectrum where available, silently falling back to the linear one otherwise
        # (e.g. z beyond the non-linear table, or method == nl_none).
        return self.get_pk_all(k, z, nonlinear = True, cdmbar = False)

    def pk_cb(self, k, z):
        """
        Return the CDM+baryon power spectrum P_cb(k,z)

        Return the CDM+baryon power spectrum P_cb(k,z) (in Mpc**3) for a given k (in
        1/Mpc) and z. The function returns the linear power spectrum
        if the user sets 'non_linear' to 'no', and the non-linear
        power spectrum otherwise.
        This function requires that the 'ouput' field contains at least 'mPk'.

        Parameters
        ----------
        k : float
            Wavenumber
        z : float
            Redshift

        Returns
        -------
        pk_cb : float
            CDM+baryon power spectrum
        """
        self.compute(["fourier"])

        if (self.pt.has_pk_matter == False):
            raise CosmoSevereError("No power spectrum computed. You must add mPk to the list of outputs.")

        if (self.fo.has_pk_cb == False):
            raise CosmoSevereError("P_cb not computed (probably because there are no massive neutrinos) so you cannot ask for it")

        _warn_deprecated("pk_cb is deprecated and will be removed in the future. Instead, call get_pk_all(k, z, pk_outputs, cdmbar) with pk_outputs='linear' or 'nonlinear', and cdmbar = True.")

        # nonlinear=True (legacy argument of get_pk_all) reproduces this function's old behaviour:
        # non-linear spectrum where available, silently falling back to the linear one otherwise.
        return self.get_pk_all(k, z, nonlinear = True, cdmbar = True)

    def pk_lin_at_k_and_z(self, k, z, pk_output, index_pk):
        """
        Gives the linear/numerical nowiggle/analytical nowiggle
        total matter/cdm+b pk (in Mpc**3) for a given k (in 1/Mpc) and z

        .. note::

            there is an additional check that output contains `mPk`,
            because otherwise a segfault will occur

        Parameters
        ----------
        k : float
            Wavenumber
        z : float
            Redshift
        pk_output: string
            Type of required output spectrum  ("linear", "numerical_nowiggle", "analytical_nowiggle")
        index_pk : string
            Whether to retunr the total matter ("m") or CDM+baryon ("cb") power spectrum

        Returns
        -------
        pk_lin : float
            Required power spectrum
        """

        self.compute(["fourier"])

        if pk_output == "numerical_nowiggle":
            if (self.fo.has_pk_numerical_nowiggle == False):
                raise CosmoSevereError("No power spectrum computed. You must set `numerical_nowiggle` to `yes` in input")

        elif pk_output == "analytical_nowiggle":
            if (self.fo.has_pk_analytic_nowiggle == False):
                raise CosmoSevereError("No analytic nowiggle spectrum computed. You must set `analytic_nowiggle` to `yes` in input")

        elif not pk_output == "linear":
            raise CosmoSevereError(f"Incorrect input for 'pk_output'. You have: {pk_output}, but it must be one of\n"
                                    "'linear', 'numerical_nowiggle', 'analytical_nowiggle'.")

        if index_pk == "m":
            cdmbar = False
        elif index_pk == "cb":
            cdmbar = True
        else:
            raise CosmoSevereError("Incorrect input for 'index_pk'. You have: {index_pk}, but it must be one of"
                                    "'m', 'cb'.")

        _warn_deprecated('pk_lin_at_k_and_z is deprecated and will be removed in the future. Instead, call get_pk_all(k, z, pk_output, cdmbar) with cdmbar = True or False.')

        return self.get_pk_all(k, z, pk_output = pk_output, cdmbar = cdmbar)

    def pk_lin(self, k, z):
        """
        Return the linear total matter power spectrum P_m(k,z).
        This function is deprecated, use pk_lin_at_k_and_z instead

        Return the linear total matter power spectrum P_m(k,z) (in Mpc**3) for a given k (in
        1/Mpc) and z. The function returns the linear power spectrum
        in all cases, independently of what the user sets for 'non_linear'.
        This function requires that the 'ouput' field contains at least 'mPk'.

        Parameters
        ----------
        k : float
            Wavenumber
        z : float
            Redshift

        Returns
        -------
        pk_lin : float
            Linear total matter power spectrum
        """

        _warn_deprecated("pk_lin is deprecated and will be removed in the future. Instead, call get_pk_all(k, z, pk_outputs, cdmbar) with pk_outputs='linear' and cdmbar = False.")

        return self.get_pk_all(k, z, pk_output = "linear", cdmbar = False)

    def pk_cb_lin(self, k, z):
        """
        Return the linear CDM+baryon power spectrum P_cb(k,z).
        This function is deprecated, use pk_lin_at_k_and_z instead

        Return the linear CDM+baryon power spectrum P_cb(k,z) (in Mpc**3) for a given k (in
        1/Mpc) and z. The function returns the linear power spectrum
        in all cases, independently of what the user sets for 'non_linear'.
        This function requires that the 'ouput' field contains at least 'mPk'.

        Parameters
        ----------
        k : float
            Wavenumber
        z : float
            Redshift

        Returns
        -------
        pk_cb_lin : float
            Linear CDM+baryon power spectrum
        """
        self.compute(["fourier"])

        if (self.pt.has_pk_matter == False):
            raise CosmoSevereError("No power spectrum computed. You must add mPk to the list of outputs.")

        if (self.fo.has_pk_cb == False):
            raise CosmoSevereError("P_cb not computed by CLASS (probably because there are no massive neutrinos)")

        _warn_deprecated("pk_cb_lin is deprecated and will be removed in the future. Instead, call get_pk_all(k, z, pk_outputs, cdmbar) with pk_outputs='linear' and cdmbar = True.")

        return self.get_pk_all(k, z, pk_output = "linear", cdmbar = True)

    def pk_numerical_nw(self, k, z):
        """
        Return the no-wiggle (smoothed) linear matter power spectrum P_m(k,z).
        This function is deprecated, use pk_lin_at_k_and_z instead

        Return the no-wiggle (smoothed) linear matter power spectrum P_m(k,z) (in Mpc**3) for a given k (in
        1/Mpc) and z. A smoothing algorithm infers this spectrum from the full linear matter power spectrum.
        This function requires that the 'ouput' field contains at least 'mPk', and 'numerical_nowiggle' is set to 'yes'.

        Parameters
        ----------
        k : float
            Wavenumber
        z : float
            Redshift

        Returns
        -------
        pk_numerical_nw : float
            No-wiggle linear matter power spectrum
        """

        _warn_deprecated("pk_numerical_nw is deprecated and will be removed in the future. Instead, call get_pk_all(k, z, pk_outputs, cdmbar) with pk_outputs='numerical_nowiggle' and cdmbar = False.")

        return self.get_pk_all(k, z, pk_output = "numerical_nowiggle", cdmbar = False)

    def pk_analytic_nw(self,k):
        """
        Return an analytic approximation to the no-wiggle linear matter power spectrum P_m(k) at z=0.
        This function is deprecated, use pk_lin_at_k_and_z instead

        Return an analytic approximation to the linear matter power spectrum P_m(k) (in Mpc**3) for a given k (in
        1/Mpc) and at z=0, without BAO features. The calculation is based on the Eisenstein & Hu fitting formulas.
        This function requires that the 'ouput' field contains at least 'mPk', and 'analytic_nowiggle' is set to 'yes'.

        Parameters
        ----------
        k : float
            Wavenumber

        Returns
        -------
        pk_analytic_nw : float
            Analytic approximation to no-wiggle linear matter power spectrum
        """

        _warn_deprecated("pk_analytic_nw is deprecated and will be removed in the future. Instead, call get_pk_all(k, z, pk_outputs, cdmbar) with pk_outputs='analytical_nowiggle' and cdmbar = False.")
        z = 0.
        return self.get_pk_all(k, z, pk_output = "analytical_nowiggle", cdmbar = False)


    def get_pk(self, k, z, k_size, z_size, mu_size):
        """
        Return the total matter power spectrum P_m(k,z) for a 3D array of k and a 1D array of z

        Return the total matter power spectrum P_m(k,z) (in Mpc**3)
        for a 3D array of k values (in 1/Mpc) and z values. The array
        of k values must be indexed as k[index_k,index_z,index_mu],
        the one of z values as z[index_z]. This function is useful in
        the context of likelihoods describing spectroscopic galaxy
        redshift, when there is a different k-list for each redhsift
        and each value of the angle mu between the line-of-sight and
        the measured two-point correlation function. The function
        returns a grid of values for the linear power spectrum if the
        user sets 'non_linear' to 'no', and for the non-linear power
        spectrum otherwise.  This function requires that the 'ouput'
        field contains at least 'mPk'.

        Parameters
        ----------
        k : float array
            Wavenumber array indexed as k[index_k,index_z,index_mu]
        z : float array
            Redshift array indexed as z[index_z]
        k_size : int
            Number of k values for each index_z and index_mu
        z_size : int
            Number of redshift values
        mu_size : int
            Number of k values for each index_k and index_z

        Returns
        -------
        pk : float
            Grid of total matter power spectrum indexed as pk[index_k,index_z,index_mu]
        """

        pk = np.zeros((k_size, z_size, mu_size), dtype='float64')

        _warn_deprecated("get_pk is deprecated and will be removed in the future. Instead, call get_pk_all(k, z, pk_outputs, cdmbar) with pk_outputs='linear' or 'non_linear' and cdmbar = False.")

        # nonlinear=True (legacy argument of get_pk_all) reproduces this function's old behaviour:
        # non-linear spectrum where available, silently falling back to the linear one otherwise.
        for index_mu in range(mu_size):
            pk[:, :, index_mu] = self.get_pk_all(k[:, :, index_mu].T, z, nonlinear = True, cdmbar = False, interpolation = 'accurate').T

        return pk


    def get_pk_cb(self, k, z, k_size, z_size, mu_size):
        """
        Return the CDM+baryon power spectrum P_cb(k,z) for a 3D array of k and a 1D array of z

        Return the CDM+baryon power spectrum P_m(k,z) (in Mpc**3)
        for a 3D array of k values (in 1/Mpc) and z values. The array
        of k values must be indexed as k[index_k,index_z,index_mu],
        the one of z values as z[index_z]. This function is useful in
        the context of likelihoods describing spectroscopic galaxy
        redshift, when there is a different k-list for each redhsift
        and each value of the angle mu between the line-of-sight and
        the measured two-point correlation function. The function
        returns a grid of values for the linear power spectrum if the
        user sets 'non_linear' to 'no', and for the non-linear power
        spectrum otherwise.  This function requires that the 'ouput'
        field contains at least 'mPk'.

        Parameters
        ----------
        k : float array
            Wavenumber array indexed as k[index_k,index_z,index_mu]
        z : float array
            Redshift array indexed as z[index_z]
        k_size : int
            Number of k values for each index_z and index_mu
        z_size : int
            Number of redshift values
        mu_size : int
            Number of k values for each index_k and index_z

        Returns
        -------
        pk_cb : float
            Grid of CDM+baryon power spectrum indexed as pk_cb[index_k,index_z,index_mu]
        """
        self.compute(["fourier"])

        if (self.pt.has_pk_matter == False):
            raise CosmoSevereError("No power spectrum computed. You must add mPk to the list of outputs.")

        if (self.fo.has_pk_cb == False):
            raise CosmoSevereError("P_cb not computed (probably because there are no massive neutrinos) so you cannot ask for it")

        pk_cb = np.zeros((k_size, z_size, mu_size), dtype='float64')

        _warn_deprecated("get_pk_cb is deprecated and will be removed in the future. Instead, call get_pk_all(k, z, pk_outputs, cdmbar) with pk_outputs='linear' or 'non_linear' and cdmbar = True.")

        # nonlinear=True (legacy argument of get_pk_all) reproduces this function's old behaviour:
        # non-linear spectrum where available, silently falling back to the linear one otherwise.
        for index_mu in range(mu_size):
            pk_cb[:, :, index_mu] = self.get_pk_all(k[:, :, index_mu].T, z, nonlinear = True, cdmbar = True, interpolation = 'accurate').T

        return pk_cb


    def get_pk_lin(self, k, z, k_size, z_size, mu_size):
        """
        Return the linear total matter power spectrum P_m(k,z) for a 3D array of k and a 1D array of z

        Return the linear total matter power spectrum P_m(k,z) (in
        Mpc**3) for a 3D array of k values (in 1/Mpc) and z
        values. The array of k values must be indexed as
        k[index_k,index_z,index_mu], the one of z values as
        z[index_z]. This function is useful in the context of
        likelihoods describing spectroscopic galaxy redshift, when
        there is a different k-list for each redhsift and each value
        of the angle mu between the line-of-sight and the measured
        two-point correlation function. The function always returns a
        grid of values for the linear power spectrum, independently of
        what the user sets for 'non_linear'.  This function requires
        that the 'ouput' field contains at least 'mPk'.

        Parameters
        ----------
        k : float array
            Wavenumber array indexed as k[index_k,index_z,index_mu]
        z : float array
            Redshift array indexed as z[index_z]
        k_size : int
            Number of k values for each index_z and index_mu
        z_size : int
            Number of redshift values
        mu_size : int
            Number of k values for each index_k and index_z

        Returns
        -------
        pk : float
            Grid of linear total matter power spectrum indexed as pk[index_k,index_z,index_mu]
        """
        pk = np.zeros((k_size,z_size,mu_size),'float64')

        _warn_deprecated("get_pk_lin is deprecated and will be removed in the future. Instead, call get_pk_all(k, z, pk_outputs, cdmbar) with pk_outputs='linear' and cdmbar = False.")

        for index_mu in range(mu_size):
            pk[:, :, index_mu] = self.get_pk_all(k[:, :, index_mu].T, z, pk_output = "linear", cdmbar = False, interpolation = 'accurate').T

        return pk

    def get_pk_cb_lin(self, k, z, k_size, z_size, mu_size):
        """
        Return the linear CDM+baryon power spectrum P_cb(k,z) for a 3D array of k and a 1D array of z

        Return the linear CDM+baryon matter power spectrum P_m(k,z) (in
        Mpc**3) for a 3D array of k values (in 1/Mpc) and z
        values. The array of k values must be indexed as
        k[index_k,index_z,index_mu], the one of z values as
        z[index_z]. This function is useful in the context of
        likelihoods describing spectroscopic galaxy redshift, when
        there is a different k-list for each redhsift and each value
        of the angle mu between the line-of-sight and the measured
        two-point correlation function. The function always returns a
        grid of values for the linear power spectrum, independently of
        what the user sets for 'non_linear'.  This function requires
        that the 'ouput' field contains at least 'mPk'.

        Parameters
        ----------
        k : float array
            Wavenumber array indexed as k[index_k,index_z,index_mu]
        z : float array
            Redshift array indexed as z[index_z]
        k_size : int
            Number of k values for each index_z and index_mu
        z_size : int
            Number of redshift values
        mu_size : int
            Number of k values for each index_k and index_z

        Returns
        -------
        pk_cb : float
            Grid of linear CDM+baryon power spectrum indexed as pk_cb[index_k,index_z,index_mu]
        """
        self.compute(["fourier"])

        if (self.pt.has_pk_matter == False):
            raise CosmoSevereError("No power spectrum computed. You must add mPk to the list of outputs.")

        if (self.fo.has_pk_cb == False):
            raise CosmoSevereError("P_cb not computed by CLASS (probably because there are no massive neutrinos)")

        pk_cb = np.zeros((k_size,z_size,mu_size),'float64')

        _warn_deprecated("get_pk_cb_lin is deprecated and will be removed in the future. Instead, call get_pk_all(k, z, pk_outputs, cdmbar) with pk_outputs='linear' and cdmbar = True.")

        for index_mu in range(mu_size):
            pk_cb[:, :, index_mu] = self.get_pk_all(k[:, :, index_mu].T, z, pk_output = "linear", cdmbar = True, interpolation = 'accurate').T

        return pk_cb

    def get_pk_all(self, k, z, nonlinear = None, cdmbar = False, z_axis_in_k_arr = 0, interpolation_kind='cubic', pk_output = None, interpolation = 'fast'):
        """
        Return different versions of the power spectrum P(k,z) for arrays of k and z with arbitrary shapes

        Return different versions of the power spectrum P_m(k,z) (in Mpc**3)
        for arrays of k values (in 1/Mpc) and z values with arbitrary shape.
        The optional argument nonlinear (already there in old wrapper python/classy.pyx) can be set to True for
        non-linear (default) or False for linear.
        Alternatively, the new optional argument pk_output can be set to 'linear' (default), 'non_linear',
        'numerical_nowiggle' or 'analytical_nowiggle'. Only one of 'nonlinear' and 'pk_output' may be passed;
        passing both raises a CosmoSevereError. If neither is passed, the function behaves as with nonlinear=True:
        it returns the non-linear spectrum where available, and silently falls back to the linear spectrum
        otherwise. An explicit pk_output='non_linear' instead raises an error outside the non-linear regime.
        The optional argument cdmbar can be set to False for total matter (default) or True for CDM+baryon. It makes a difference only in presence of massive neutrinos.
        For multi-dimensional k-arrays, the function assumes that one of the dimensions is the z-axis.
        The optional argument z_axis_in_k_arr specifies the integer position of the z_axis within the n-dimensional k array (default:0).
        This function requires that the 'ouput' field contains at least 'mPk'.
        The function returns a grid of values for the power spectrum, with the same shape as the input k grid.
        The optional argument interpolation controls how P(k,z) is obtained for an array of k values at a given z.
        If interpolation='fast' (default), P(k,z) is evaluated once on CLASS's own internal k grid (at the given z),
        and then interpolated in ln(k) (using interpolation_kind) onto the requested k values: this is fast, but
        the result depends on the resolution of the internal k grid, and k must lie within its range.
        If interpolation='accurate', P(k,z) is instead evaluated within the CLASS C code at every single requested (k,z)
        pair (same method as pk()/pk_cb()/pk_lin()/pk_cb_lin()): this is slower (one CLASS call per point), but
        does not depend on interpolation_kind, matches those scalar functions exactly, and also supports k values
        below the internal grid's minimum (through CLASS's own extrapolation) and k=0.

        Parameters
        ----------
        k : float array
            Wavenumber array, arbitrary shape
        z : float array
            Redshift array, arbitrary shape
        nonlinear : bool, optional
            Whether to return the non-linear spectrum instead of the linear one.
            This argument is still understood but it is better to use instead the new argument pk_output.
            These two arguments are mutually exclusive.
        cdmbar : bool, optional
            Whether to return the CDM+baryon spectrum instead of the total matter one
        z_axis_in_k_arr : int, optional
            Position of the z_axis within the k array
        interpolation_kind : str, optional
            Flag for the interpolation kind, to be understood by interp1d() function of scipy.interpolate module
        pk_output : str, optional
            Type of requested spectrum: 'linear', 'non_linear', 'numerical_nowiggle' or 'analytical_nowiggle'.
            Mutually exclusive with nonlinear.

        Returns
        -------
        out_pk : float
            Grid of power spectrum with the same shape as input k grid
        """
        if nonlinear is not None and pk_output is not None:
            raise CosmoSevereError("get_pk_all: pass either 'nonlinear' (legacy, boolean) or 'pk_output' (string), not both")
        if interpolation not in ('fast', 'accurate'):
            raise CosmoSevereError(f"get_pk_all: 'interpolation' must be 'fast' or 'accurate', got {interpolation!r}")
        # When pk_output is not passed, that is, when legacy=True, the function reproduces its behaviour in the old wrapper:
        # it silently fall back to the linear spectrum when the non-linear one is not available, instead of raising an error
        legacy = pk_output is None
        if legacy:
            nonlinear = True if nonlinear is None else bool(nonlinear)
            pk_output = "non_linear" if nonlinear else "linear"

        self.compute(["fourier"])

        if (self.pt.has_pk_matter == False):
            raise CosmoSevereError("No power spectrum computed. You must add mPk to the list of outputs.")

        # z_axis_in_k_arr specifies the integer position of the z_axis within the n-dimensional k_arr
        # Example: 1-d k_array -> z_axis_in_k_arr = 0
        # Example: 3-d k_array with z_axis being the first axis -> z_axis_in_k_arr = 0
        # Example: 3-d k_array with z_axis being the last axis  -> z_axis_in_k_arr = 2

        # 1) Define some utilities
        # Is the user asking for a valid cdmbar?
        ispkcb = cdmbar and not (self.ba.Omega0_ncdm_tot == 0.)
        index_pk = (self.fo.index_pk_cb if ispkcb else self.fo.index_pk_m)

        # create the k array from self.fo.k
        k_out = self.fo.k[:self.fo.k_size]


        # Define a function that can write the P(k) for a given z into the pk_out array
        # Changed by Fynn
        def _write_pk(z,pk_output_,ispkcb):
            # Old: array_out_pk, array_out_pk_ic = self.fo.fourier_pk_at_z(self.pm.linear, (self.fo.pk_linear if islinear else self.fo.pk_nonlinear), z, (self.fo.index_pk_cb if ispkcb else self.fo.index_pk_m))
            array_out_pk, array_out_pk_ic = self.fo.fourier_pk_at_z(self.pm.linear, pk_output_, z, index_pk)

            return array_out_pk


        # Check what kind of non-linear redshift there is
        if pk_output == "non_linear":
            if self.fo.index_tau_min_nl == 0:
                z_max_nonlinear = np.inf
            else:
                z_max_nonlinear = self.z_of_tau(self.fo.tau[self.fo.index_tau_min_nl])
        else:
            z_max_nonlinear = -1.

        # Only get the nonlinear function where the nonlinear treatment is possible
        # Changed by Fynn
        # Old: def _islinear(z):
        def output_type(z):
            if pk_output == "linear":
                output = self.fo.pk_linear

            elif pk_output == "non_linear":
                output = self.fo.pk_nonlinear

            elif pk_output == "numerical_nowiggle":
                output = self.fo.pk_numerical_nowiggle
                if (self.fo.has_pk_numerical_nowiggle == False):
                    raise CosmoSevereError("No power spectrum computed. You must set `numerical_nowiggle` to `yes` in input")

            elif pk_output == "analytical_nowiggle":
                output = self.fo.pk_analytic_nowiggle
                if (self.fo.has_pk_analytic_nowiggle == False):
                    raise CosmoSevereError("No analytic nowiggle spectrum computed. You must set `analytic_nowiggle` to `yes` in input")


            else:
                raise CosmoSevereError(f"Incorrect input for 'pk_output'. You have {pk_output}, but it must be one of "
                                        "'linear', 'non_linear', 'numerical_nowiggle', 'analytical_nowiggle'.")



            if pk_output == "non_linear" and (z > z_max_nonlinear or (self.fo.method == self.fo.nl_none)):
                if legacy:
                    # legacy 'nonlinear=True' behaviour: silently fall back to the linear spectrum
                    output = self.fo.pk_linear
                else:
                    raise CosmoSevereError(f"\nredshift z = {z} > z_max_nonlinear = {z_max_nonlinear} is beyond the non linear regime\n"
                                            "or self.fo.method is not set to non linear, but you are using pk_output = 'non_linear'")

            return output


        # A simple wrapper for writing the P(k) in the given location and interpolating it.
        # Interpolation is performed in ln(k) (matching CLASS's own internal spline convention),
        # not in linear k: this is both more accurate and consistent with the ln(P) interpolation
        # already used here.
        def _interpolate_pk_at_z(karr,z):
            pk_out = _write_pk(z, output_type(z),ispkcb)
            interp_func = interp1d(np.log(k_out), np.log(pk_out), kind=interpolation_kind, copy=True)
            with np.errstate(divide='ignore'):
                log_karr = np.log(karr)
            return np.exp(interp_func(log_karr))

        # An exact (non-interpolating) alternative to _interpolate_pk_at_z: evaluates P(k,z)
        # point by point, through the same CLASS call used by the scalar pk()/pk_cb()/pk_lin()/pk_cb_lin()
        # functions (fourier_pk_at_k_and_z). Slower (one CLASS call per (k,z) point, each of which
        # internally re-splines in z), but does not depend on interpolation_kind nor on the resolution
        # of CLASS's internal k grid, and supports k below that grid's minimum (via CLASS's own
        # extrapolation) as well as k=0.
        def _exact_pk_at_z(karr, z):
            out_type = output_type(z)
            karr = np.asarray(karr, dtype=np.float64)
            flat = karr.ravel()
            res = np.empty(flat.shape)
            for i, kv in enumerate(flat):
                res[i], _ = self.fo.fourier_pk_at_k_and_z(out_type, kv, z, index_pk)
            return res.reshape(karr.shape)

        _pk_at_z = _interpolate_pk_at_z if interpolation == 'fast' else _exact_pk_at_z

        # 2) Check if z array, or z value
        if not isinstance(z,(list, np.ndarray)):
            # Only single z value was passed -> k could still be an array of arbitrary dimension
            if not isinstance(k,(list, np.ndarray)):
                # Only single z value AND only single k value -> just return a value
                # This iterates over ALL remaining dimensions
                out_pk, array_out_pk_ic = self.fo.fourier_pk_at_k_and_z(output_type(z), k, z, index_pk)

                return out_pk

            else:
                k_arr = np.array(k)
                result = _pk_at_z(k_arr,z)
                return result

        # 3) An array of z values was passed
        k_arr = np.array(k)
        z_arr = np.array(z)
        if( z_arr.ndim != 1 ):
            raise CosmoSevereError("Can only parse one-dimensional z-arrays, not multi-dimensional")

        if( k_arr.ndim > 1 ):
            # 3.1) If there is a multi-dimensional k-array of EQUAL lenghts
            out_pk = np.empty(np.shape(k_arr))
            # Bring the z_axis to the front
            k_arr = np.moveaxis(k_arr, z_axis_in_k_arr, 0)
            out_pk = np.moveaxis(out_pk, z_axis_in_k_arr, 0)

            if( len(k_arr) != len(z_arr) ):
                raise CosmoSevereError("Mismatching array lengths of the z-array")

            for index_z in range(len(z_arr)):
                out_pk[index_z] = _pk_at_z(k_arr[index_z],z[index_z])
            # Move the z_axis back into position
            k_arr = np.moveaxis(k_arr, 0, z_axis_in_k_arr)
            out_pk = np.moveaxis(out_pk, 0, z_axis_in_k_arr)
            return out_pk
        else:
            # 3.2) If there is a multi-dimensional k-array of UNEQUAL lenghts
            if isinstance(k_arr[0],(list,np.ndarray)):
                # A very special thing happened: The user passed a k array with UNEQUAL lengths of k arrays for each z
                out_pk = []
                for index_z in range(len(z_arr)):
                    k_arr_at_z = np.array(k_arr[index_z])
                    out_pk_at_z = _pk_at_z(k_arr_at_z,z[index_z])
                    out_pk.append(out_pk_at_z)
                return out_pk

            # 3.3) If there is a single-dimensional k-array
            # The user passed a z-array, but only a 1-d k array
            # Assume thus, that the k array should be reproduced for all z
            out_pk = np.empty((len(z_arr),len(k_arr)))
            for index_z in range(len(z_arr)):
                out_pk[index_z] = _pk_at_z(k_arr,z_arr[index_z])

            return out_pk

    def get_pk_and_k_and_z(self, nonlinear=True, only_clustering_species = False, h_units=False):
        """
        Return different versions of the power spectrum P(k,z), together with the corresponding list of k and z values

        Return different versions of the power spectrum P(k,z) (in Mpc**3) together with the corresponding list
        k values (in 1/Mpc) and z values. The values are those defined internally in CLASS before interpolation. This function is useful for building interpolators.
        The optional argument nonlinear can be set to True for non-linear (default) or False for non-linear.
        The optional argument only_clustering_species can be set to False for total matter (default) or True for CDM+baryon. It makes a difference only in presence of massive neutrinos.
        The optional argument h_units, set to False by default, can be set to True to have P(k,z) in (Mpc/h)**3 and k in (h/Mpc).
        This function requires that the 'ouput' field contains at least 'mPk'.
        The function returns a 2D grid of values for the power spectrum.

        Parameters
        ----------
        nonlinear : bool, optional
            Whether to return the non-linear spectrum instead of the linear one
        only_clustering_species : bool, optional
            Whether to return the CDM+baryon spectrum instead of the total matter one
        h_units : bool, optional
            Whether to use Mpc/h and h/Mpc units instead of Mpc and 1/Mpc

        Returns
        -------
        pk : float array
            Grid of power spectrum indexed as pk[index_k, index_z]
        k : float array
            Vector of wavenumbers indexed as k[index_k]
        z : float array
            Vector of redshifts indexed as k[index_z]
        """
        self.compute(["fourier"])
        k_size = self.fo.k_size_pk

        pk = np.zeros((k_size, self.fo.ln_tau_size), dtype=np.float64)
        k = np.zeros((k_size), dtype=np.float64)
        z = np.zeros((self.fo.ln_tau_size), dtype=np.float64)

        # consistency checks
        if self.fo.has_pk_matter == False:
            raise CosmoSevereError("You ask classy to return an array of P(k,z) values, but the input parameters sent to CLASS did not require any P(k,z) calculations; add 'mPk' in 'output'")

        if nonlinear == True and self.fo.method == self.fo.nl_none:
            raise CosmoSevereError("You ask classy to return an array of nonlinear P(k,z) values, but the input parameters sent to CLASS did not require any non-linear P(k,z) calculations; add e.g. 'halofit' or 'HMcode' in 'nonlinear'")

        # check wich type of P(k) to return (total or clustering only, i.e. without massive neutrino contribution)
        if (only_clustering_species == True):
            index_pk = self.fo.index_pk_cluster
        else:
            index_pk = self.fo.index_pk_total

        # get list of redshifts
        # the ln(times) of interest are stored in self.fo.ln_tau[index_tau]
        # For nonlinear, we have to additionally cut out the linear values

        if self.fo.ln_tau_size == 1:
            raise CosmoSevereError("You ask classy to return an array of P(k,z) values, but the input parameters sent to CLASS did not require any P(k,z) calculations for z>0; pass either a list of z in 'z_pk' or one non-zero value in 'z_max_pk'")
        else:
            fo_ln_tau = self.fo.ln_tau
            for index_tau in range(self.fo.ln_tau_size):
                if index_tau == self.fo.ln_tau_size-1:
                    z[index_tau] = 0.
                else:
                    z[index_tau] = self.z_of_tau(np.exp(fo_ln_tau[index_tau]))

        # check consitency of the list of redshifts

        if nonlinear == True:
            # Check highest value of z at which nl corrections could be computed.
            # In the table tau_sampling it corresponds to index: self.fo.index_tau_min_nl

            if self.fo.index_tau_min_nl == self.fo.ln_tau_size-1:
                z_max_nonlinear = 0.
            else:
                z_max_nonlinear = self.z_of_tau(self.fo.tau[self.fo.index_tau_min_nl])


            # Check highest value of z in the requested output.
            z_max_requested = z[0]

            # The first z must be larger or equal to the second one, that is,
            # the first index must be smaller or equal to the second one.
            # If not, raise and error.
            if (z_max_requested > z_max_nonlinear and self.fo.index_tau_min_nl>0):
                raise CosmoSevereError("get_pk_and_k_and_z() is trying to return P(k,z) up to z_max=%e (the redshift range of computed pk); but the input parameters sent to CLASS (in particular ppr->nonlinear_min_k_max=%e) were such that the non-linear P(k,z) could only be consistently computed up to z=%e; increase the precision parameter 'nonlinear_min_k_max', or only obtain the linear pk"%(z_max_requested,self.pr.nonlinear_min_k_max,z_max_nonlinear))

        # get list of k

        if h_units:
            units=1./self.ba.h
        else:
            units=1

        k[:] = self.fo.k[:k_size]*units

        # get P(k,z) array
        for index_tau in range(self.fo.ln_tau_size):
            # Compute power spectrum
            if nonlinear:
                temp_pk, _ = self.fo.fourier_pk_at_z(self.pm.linear, self.fo.pk_nonlinear, z[index_tau], index_pk)
            else:
                temp_pk, _ = self.fo.fourier_pk_at_z(self.pm.linear, self.fo.pk_linear, z[index_tau], index_pk)

            # temp_pk has size self.fo.k_size, which can be larger than
            # k_size = self.fo.k_size_pk, the k-grid actually requested by the user:
            # crop it accordingly
            pk[:, index_tau] = temp_pk[:k_size]

        return pk, k, z

    def get_transfer_and_k_and_z(self, output_format='class', h_units=False):
        """
        Return a grid of transfer function of various scalar perturbations T_i(k,z) arranged in a dictionary, together with the corresponding list of k and z values

        Return a grid of transfer function of various density and/or velocity perturbations T_i(k,z) arranged in a dictionary, together with the corresponding list of k values (in 1/Mpc) and z values. The values are those defined internally in CLASS before interpolation. This function is useful for building interpolators.
        The optional argument output_format can be set to 'class' (default) or 'camb'. With output_format='class', all transfer functions will be normalised to 'curvature R=1' at initial time and are dimensionless. With output_format='camb', they are normalised to 'curvature R = -1/k^2' like in CAMB, and they have units of Mpc**2. Then, 'dTk' must be in the input: the CAMB format only outputs density transfer functions.
        When sticking to output_format='class', you also get the newtonian metric fluctuations phi and psi.
        If you set the CLASS input parameter 'extra_metric_transfer_functions' to 'yes',
        you get additional metric fluctuations in the synchronous and N-body gauges.
        The optional argument h_units, set to False by default, can be set to True to have k in (h/Mpc).
        This function requires that the 'ouput' field contains at least one of 'dTk' (for density transfer functions) or 'vTk' (for velocity transfer functions). With output_format='camb', 'dTk' must be in the input: the CAMB format only outputs density transfer functions.
        The function returns a dictionary with, for each species, a 2D grid of transfer functions.
        For simplicity, this functions can only handle scalar modes, and assumes that the user asked for a single type of initial conditions.

        Parameters
        ----------
        output_format : str, optional
            Format transfer functions according to 'class' or 'camb' convention
        h_units : bool, optional
            Whether to use h/Mpc units for k instead of 1/Mpc

        Returns
        -------
        tk : dict
            Dictionary containing all transfer functions.
            For instance, the grid of values of 'd_c' (= delta_cdm) is available in tk['d_c']
            All these grids are indexed as [index_k,index,z], for instance tk['d_c'][index_k,index,z]
        k : float array
            Vector of wavenumbers indexed as k[index_k]
        z : float array
            Vector of redshifts indexed as k[index_z]
        """

        self.compute(["transfer"])

        # consistency checks
        if (self.pt.has_density_transfers == False) and (self.pt.has_velocity_transfers == False):
            raise CosmoSevereError("You ask classy to return transfer functions, but the input parameters sent to CLASS did not require any T(k,z) calculations; add 'dTk' and/or 'vTk' in 'output'")

        if not self.pt.has_scalars:
            raise CosmoSevereError("get_transfer_and_k_and_z() has been written assuming scalar modes are requested, but you did not ask for scalars; add 's' to the input parameter 'modes'")

        index_md = self.pt.index_md_scalars

        k = np.zeros((self.pt.k_size_pk), dtype=np.float64)
        z = np.zeros((self.pt.ln_tau_size), dtype=np.float64)

        if self.pt.ic_size[index_md] > 1:
            raise CosmoSevereError("For simplicity, get_transfer_and_k_and_z() has been written assuming only a single type of initial conditions. You need to write the generalisation to cases with multiple initial conditions.")


        # check name and number of transfer functions computed by CLASS
        if output_format == "class":
            titles = self.pt.perturbations_output_titles_class_format(index_md)
        elif output_format == "camb":
            titles = self.pt.perturbations_output_titles_camb_format(index_md)
        else:
            raise CosmoSevereError(f"Invalid output format, you have: {output_format}")

        tmp = bytes(titles)
        tmp = str(tmp.decode())
        names = tmp.split("\t")[:-1]
        number_of_titles = len(names)


        # get list of redshifts
        # the ln(times) of interest are stored in self.fo.ln_tau[index_tau]

        if self.pt.ln_tau_size == 1:
            raise CosmoSevereError("You ask classy to return an array of T_x(k,z) values, but the input parameters sent to CLASS did not require any transfer function calculations for z>0; pass either a list of z in 'z_pk' or one non-zero value in 'z_max_pk'")
        else:
            pt_ln_tau = self.pt.ln_tau
            for index_tau in range(self.pt.ln_tau_size):
                if index_tau == self.pt.ln_tau_size-1:
                    z[index_tau] = 0.
                else:
                    z[index_tau] = self.z_of_tau(np.exp(pt_ln_tau[index_tau]))

        # get list of k

        if h_units:
            units=1./self.ba.h
        else:
            units=1

        # same k values as get_pk_and_k_and_z(): the first k_size_pk values of the
        # perturbation wavenumbers (the others are only needed for the C_l)
        k_size = self.pt.k_size_pk
        k[:] = self.pt.k[index_md][:k_size]*units

        # create output dictionary
        tk = {}
        for index_type,name in enumerate(names):
            if index_type > 0:
                tk[name] = np.zeros((k_size, len(z)),'float64')

        # get T(k,z) array

        for index_tau in range(len(z)):
            if output_format == "class":
                data = self.pt.perturbations_output_data_at_index_tau_class_format(index_md, index_tau)
            else:
                data = self.pt.perturbations_output_data_at_index_tau_camb_format(index_md, index_tau)


            for index_type,name in enumerate(names):
                if index_type > 0:
                    tk[name][:, index_tau] = data[index_type:k_size*number_of_titles:number_of_titles]

        return tk, k, z

    def get_Weyl_pk_and_k_and_z(self, nonlinear=False, h_units=False):
        """
        Return the power spectrum of the perturbation [k^2*(phi+psi)/2](k,z), together with the corresponding list of k and z values

        Return the power spectrum of the perturbation [k^2*(phi+psi)/2](k,z), where (phi+psi)/2 is the Weyl potential transfer function, together with the corresponding list of k values (in 1/Mpc) and z values. The values are those defined internally in CLASS before interpolation. This function is useful for building interpolators.
        Note that this function first gets P(k,z) and then corrects the output
        by the ratio of transfer functions [k^2(phi+psi)/d_m]^2.
        The optional argument nonlinear can be set to True for non-linear (default) or False for non-linear.
        The optional argument h_units, set to False by default, can be set to True to have k in (h/Mpc).
        This function requires that the 'ouput' field contains at least one of 'mTk' or 'vTk'.
        The function returns a 2D grid of values for the Weyl potential.

        Parameters
        ----------
        nonlinear : bool, optional
            Whether to return the non-linear spectrum instead of the linear one
        h_units : bool, optional
            Whether to use Mpc/h and h/Mpc units instead of Mpc and 1/Mpc

        Returns
        -------
        Weyl_pk : float array
            Grid of Weyl_pk indexed as Weyl_pk[index_k, index_z]
        k : float array
            Vector of wavenumbers indexed as k[index_k]
        z : float array
            Vector of redshifts indexed as k[index_z]
        """
        self.compute(["fourier"])

        input_nonlinear = nonlinear
        input_h_units = h_units

        # get total matter power spectrum
        pk, k_pk, z_pk = self.get_pk_and_k_and_z(nonlinear=input_nonlinear, only_clustering_species = False, h_units=input_h_units)

        # get transfer functions
        tk_and_k_and_z = {}
        tk_and_k_and_z, k_tf, z_tf = self.get_transfer_and_k_and_z(output_format='class',h_units=input_h_units)

        if not (np.array_equal(k_pk, k_tf) and np.array_equal(z_pk, z_tf)):
            raise CosmoSevereError("Mismatch in the returned sizes for transfer and fourier -- Weyl spectrum computation not possible in this case with the implemented algorithm. Please contact the developers")


        phi = tk_and_k_and_z['phi']
        psi = tk_and_k_and_z['psi']
        d_m = tk_and_k_and_z['d_m']


        # rescale total matter power spectrum to get the Weyl power spectrum times k**4
        # (the latter factor is just a convention. Since there is a factor k**2 in the Poisson equation,
        # this rescaled Weyl spectrum has a shape similar to the matter power spectrum).
        Weyl_pk = pk * ((phi+psi)/2./d_m)**2 * k_pk[:, None]**4

        return Weyl_pk, k_pk, z_pk

    def sigma(self, R, z, h_units = False):
        """
        Return sigma (total matter) for radius R and redhsift z

        Return sigma, the root mean square (rms) of the relative density fluctuation of
        total matter (dimensionless) in spheres of radius R at redshift z. If R= 8 h/Mpc this will be the usual sigma8(z).
        If the user passes a single value of R and z, the function returns sigma(R,z).
        If the use rpasses an array of R and/or z values, the function sets the shape of the returned grid of sigma(R,z) accordingly.

        If h_units = False (default), R is in unit of Mpc and sigma8 is obtained for R = 8/h.
        If h_units = True, R is in unit of Mpc/h and sigma8 is obtained for R = 8.

        This function requires that the 'ouput' field contains at
        least 'mPk' and that 'P_k_max_h/Mpc' or 'P_k_max_1/Mpc' are
        such that k_max is bigger or equal to 1 h/Mpc.

        Parameters
        ----------
        R : float
            Radius of the spheres in which the rms is computed (single value or array)
        z : float
            Redshift (single value or array)
        h_units : bool, optional
            Whether to use Mpc/h instead of Mpc for R

        Returns
        -------
        sigma : float
            Rms of density fluctuation of total matter (single value or grid of values)
        """
        self.compute(["fourier"])

        zarr = np.atleast_1d(z).astype(np.float64)
        Rarr = np.atleast_1d(R).astype(np.float64)

        if (self.pt.has_pk_matter == False):
            raise CosmoSevereError("No power spectrum computed. In order to get sigma(R,z) you must add mPk to the list of outputs.")

        if (self.pt.k_max_for_pk < self.ba.h):
            raise CosmoSevereError("In order to get sigma(R,z) you must set 'P_k_max_h/Mpc' to 1 or bigger, in order to have k_max > 1 h/Mpc.")

        R_in_Mpc = (Rarr if not h_units else Rarr/self.ba.h)

        pairs = np.array(np.meshgrid(zarr,R_in_Mpc)).T.reshape(-1,2)

        sigmas = np.empty(pairs.shape[0])
        for ip, pair in enumerate(pairs):
            # TODO: testing required
            sigmas[ip] = self.fo.fourier_sigmas_at_z(pair[1], pair[0], self.fo.index_pk_m, self.fo.out_sigma)

        return (sigmas[0] if (np.isscalar(z) and np.isscalar(R)) else np.squeeze(sigmas.reshape(len(zarr),len(Rarr))))

    def sigma_cb(self, R, z, h_units = False):
        """
        Return sigma_cb (CDM+baryon) for radius R and redhsift z

        Return sigma_cb, the root mean square (rms) of the relative density fluctuation of
        CDM+baryon (dimensionless) in spheres of radius R at redshift z. If R= 8 h/Mpc this will be the usual sigma8_cb(z).
        If the user passes a single value of R and z, the function returns sigma_cb(R,z).
        If the user passes an array of R and/or z values, the function sets the shape of the returned grid of sigma_cb(R,z) accordingly.

        If h_units = False (default), R is in unit of Mpc and sigma8_cb is obtained for R = 8/h.
        If h_units = True, R is in unit of Mpc/h and sigma8_cb is obtained for R = 8.

        This function requires that the 'ouput' field contains at
        least 'mPk' and that 'P_k_max_h/Mpc' or 'P_k_max_1/Mpc' are
        such that k_max is bigger or equal to 1 h/Mpc.

        Parameters
        ----------
        R : float
            Radius of the spheres in which the rms is computed (single value or array)
        z : float
            Redshift (single value or array)
        h_units : bool, optional
            Whether to use Mpc/h instead of Mpc for R

        Returns
        -------
        sigma_cb : float
            Rms of density fluctuation of CDM+baryon (single value or grid of values)
        """
        self.compute(["fourier"])

        zarr = np.atleast_1d(z).astype(np.float64)
        Rarr = np.atleast_1d(R).astype(np.float64)

        if (self.pt.has_pk_matter == False):
            raise CosmoSevereError("No power spectrum computed. In order to get sigma(R,z) you must add mPk to the list of outputs.")

        if (self.fo.has_pk_cb == False):
            raise CosmoSevereError("sigma_cb not computed by CLASS (probably because there are no massive neutrinos)")

        if (self.pt.k_max_for_pk < self.ba.h):
            raise CosmoSevereError("In order to get sigma(R,z) you must set 'P_k_max_h/Mpc' to 1 or bigger, in order to have k_max > 1 h/Mpc.")

        R_in_Mpc = (Rarr if not h_units else Rarr/self.ba.h)

        pairs = np.array(np.meshgrid(zarr,R_in_Mpc)).T.reshape(-1,2)

        sigmas_cb = np.empty(pairs.shape[0])
        for ip, pair in enumerate(pairs):
            # TODO: testing required
            sigmas_cb[ip] = self.fo.fourier_sigmas_at_z(pair[1], pair[0], self.fo.index_pk_cb, self.fo.out_sigma)

        return (sigmas_cb[0] if (np.isscalar(z) and np.isscalar(R)) else np.squeeze(sigmas_cb.reshape(len(zarr),len(Rarr))))

    def pk_tilt(self, k, z):
        """
        Return the logarithmic slope of the linear matter power spectrum at k and z

        Return the logarithmic slope of the linear matter power
        spectrum, d ln P / d ln k (dimensionless), at a given
        wavenumber k (units of 1/Mpc) and redshift z.

        This function requires that the 'ouput' field contains at
        least 'mPk'.

        Parameters
        ----------
        k : float
            Wavenumber
        z : float
            Redshift

        Returns
        -------
        pk_tilt : float
            Logarithmic slope
        """
        self.compute(["fourier"])

        if (self.pt.has_pk_matter == False):
            raise CosmoSevereError("No power spectrum computed. In order to get pk_tilt(k,z) you must add mPk to the list of outputs.")

        if (k < self.fo.k[1] or k > self.fo.k[self.fo.k_size-2]):
            raise CosmoSevereError("In order to get pk_tilt at k=%e 1/Mpc, you should compute P(k,z) in a wider range of k's"%k)

        pk_tilt = self.fo.fourier_pk_tilt_at_k_and_z(self.fo.pk_linear, k, z, self.fo.index_pk_total)

        return pk_tilt

    def angular_distance(self, z):
        """
        Return the angular diameter distance at z

        Return the angular diameter distance (units of Mpc) at redshift z.
        If the user passes a single value of z, the function returns angular_distance(z).
        If the user passes an array of z values, the function sets the shape of angular_distance(z) accordingly.

        Parameters
        ----------
        z : float
            Redshift (single value or array)

        Returns
        -------
        angular_distance : float
            Angular distance (single value or array)
        """
        self.compute(["background"])
        zarr = np.atleast_1d(z).astype(np.float64)

        D_A = np.empty_like(zarr)
        for iz, redshift in enumerate(zarr):
            last_index, array_pvecback = self.ba.background_at_z(redshift, self.ba.long_info, self.ba.inter_normal)

            D_A[iz] = array_pvecback[self.ba.index_bg_ang_distance]

        return (D_A[0] if np.isscalar(z) else D_A)

    def angular_distance_from_to(self, z1, z2):
        """
        Return the angular diameter distance of object at z2 as seen by observer at z1

        Return the angular diameter distance (units of Mpc) of object
        at z2 as seen by observer at z1, that is,
        sin_K((chi2-chi1)*np.sqrt(|k|))/np.sqrt(|k|)/(1+z2).  If
        z1>z2, returns zero.

        Parameters
        ----------
        z1 : float
            Observer redshift
        z2 : float
            Source redshift

        Returns
        -------
        angular_distance_from_to : float
            Angular distance
        """
        self.compute(["background"])
        if z1>=z2:
            return 0.

        else:
            last_index, array_pvecback1 = self.ba.background_at_z(z1, self.ba.long_info, self.ba.inter_normal)
            last_index, array_pvecback2 = self.ba.background_at_z(z2, self.ba.long_info, self.ba.inter_normal)

            # This is the comoving distance to object at z1 and z2
            chi1 = array_pvecback1[self.ba.index_bg_conf_distance]
            chi2 = array_pvecback2[self.ba.index_bg_conf_distance]

            if self.ba.K == 0:
                return (chi2-chi1)/(1+z2)
            elif self.ba.K > 0:
                return np.sin(np.sqrt(self.ba.K)*(chi2-chi1))/np.sqrt(self.ba.K)/(1+z2)
            elif self.ba.K < 0:
                return np.sinh(np.sqrt(-self.ba.K)*(chi2-chi1))/np.sqrt(-self.ba.K)/(1+z2)

    def comoving_distance(self, z):
        """
        Return the comoving distance at z

        Return the comoving distance (units of Mpc) at redshift z.
        If the user passes a single value of z, the function returns comoving_distance(z).
        If the user passes an array of z values, the function sets the shape of comoving_distance(z) accordingly.

        Parameters
        ----------
        z : float
            Redshift (single value or array)

        Returns
        -------
        r : float
            Comoving distance (single value or array)
        """
        self.compute(["background"])
        zarr = np.atleast_1d(z).astype(np.float64)

        r = np.empty_like(zarr)
        for iz, redshift in enumerate(zarr):
            last_index, array_pvecback = self.ba.background_at_z(redshift, self.ba.long_info, self.ba.inter_normal)
            r[iz] = array_pvecback[self.ba.index_bg_conf_distance]

        return (r[0] if np.isscalar(z) else r)

    def scale_independent_growth_factor(self, z):
        """
        Return the scale-independent growth factor at z

        Return the scale-independent growth factor D(z) for CDM
        perturbations (dimensionless).  CLASS finds this quantity by
        solving the background equation D'' + a H D' + 3/2 a^2 \rho_M
        D = 0, where ' stands for a derivative w.r.t conformal time. D
        is normalized to 1 today. By default, in this equation, rho_M
        is obtained by summing over baryons and cold dark matter
        (possibly including interacting CDM), but not over
        rho_ncdm. This means that in models with massive neutrinos D
        is a approximation for the growth factor in the small-scale
        (large-k) limit (the limit in which neutrinos free stream).

        Parameters
        ----------
        z : float
            Desired redshift

        Returns
        -------
        D : float
            Scale-independent growth factor D(z)
        """
        self.compute(["background"])
        zarr = np.atleast_1d(z).astype(np.float64)

        D = np.empty_like(zarr)
        for iz, redshift in enumerate(zarr):
            last_index, array_pvecback = self.ba.background_at_z(redshift, self.ba.long_info, self.ba.inter_normal)

            D[iz] = array_pvecback[self.ba.index_bg_D]

        return (D[0] if np.isscalar(z) else D)

    def scale_independent_growth_factor_f(self, z):
        """
        Return the scale-independent growth rate at z

        Return the scale-independent growth rate f(z) = (d ln D / d ln
        a) for CDM perturbations (dimensionless). CLASS finds D by
        solving the background equation D'' + a H D' + 3/2 a^2 \rho_M
        D = 0, where ' stands for a derivative w.r.t conformal
        time. By default, in this equation, rho_M is obtained by
        summing over baryons and cold dark matter (possibly including
        interacting CDM), but not over rho_ncdm. This means that in
        models with massive neutrinos f is a approximation for the
        growth rate in the small-scale (large-k) limit (the limit in
        which neutrinos free stream).

        Parameters
        ----------
        z : float
            Desired redshift

        Returns
        -------
        f : float
            Scale-independent growth rate f(z)
        """
        self.compute(["background"])
        zarr = np.atleast_1d(z).astype(np.float64)
        f = np.empty_like(zarr)

        for iz, redshift in enumerate(zarr):
            last_index, array_pvecback = self.ba.background_at_z(redshift, self.ba.long_info, self.ba.inter_normal)
            f[iz] = array_pvecback[self.ba.index_bg_f]

        return (f[0] if np.isscalar(z) else f)

    def scale_dependent_growth_factor_f(self, k, z, h_units=False, nonlinear=False):
        """
        Return the scale-dependent growth rate of total matter at z

        Return the scale-dependent growth rate for total matter perturbations (dimensionless):

        f(k,z) = (d ln delta_m / d ln a)

        The growth rate is actually inferred from the matter power
        spectrum rather than from the delta_m perturbation, as:

        f(k,z)= 1/2 * [d ln P_m(k,a) / d ln a] = - 0.5 * (1+z) * [d ln P_m(k,z) / d z]

        where P_m(k,z) is the total matter power spectrum. This is
        evaluated using a numerical derivative computed with the
        function UnivariateSpline of the module scipy.interpolate
        (with option s=0 in UnivariateSpline).

        If h_units = False (default), k is in unit of 1/Mpc.
        If h_units = True, k is in unit of h/Mpc.

        If nonlinear=False (default), estimate f from the linear power spectrum.
        If nonlinear=True, estimate f from the non-linear power spectrum.

        This function requires that the 'ouput' field contains at
        least 'mPk'. It also requires that the user asks for P(k,z) at redshifts
        larger than 0, or sets 'z_max_pk' to a non-zero value.

        Parameters
        ----------
        k : float
            Wavenumber
        z : float
            Redshift
        h_units : bool, optional
            Whether to pass k in units of h/Mpc instead of 1/Mpc
        nonlinear : bool, optional
            Whether to compute f from the non-linear power spectrum instead of the linear one

        Returns
        -------
        f : float
            Scale-dependent growth rate f(k,z)
        """
        self.compute(["fourier"])

        # build array of z values at wich P(k,z) was pre-computed by class (for numerical derivative)
        # check that P(k,z) was stored at different zs
        if self.fo.ln_tau_size > 1:
            # check that input z is in stored range
            z_max = self.z_of_tau(np.exp(self.fo.ln_tau[0]))
            if (z<0) or (z>z_max):
                raise CosmoSevereError("You asked for f(k,z) at a redshift %e outside of the computed range [0,%e]"%(z,z_max))
            # create array of zs in growing z order (decreasing tau order)
            z_array = np.empty(self.fo.ln_tau_size)
            # first redshift is exactly zero
            z_array[0]=0.
            # next values can be inferred from ln_tau table
            if (self.fo.ln_tau_size>1):
                fo_ln_tau = self.fo.ln_tau
                for i in range(1,self.fo.ln_tau_size):
                    z_array[i] = self.z_of_tau(np.exp(fo_ln_tau[self.fo.ln_tau_size-1-i]))
        else:
            raise CosmoSevereError("You asked for the scale-dependent growth factor: this requires numerical derivation of P(k,z) w.r.t z, and thus passing a non-zero input parameter z_max_pk")

        # if needed, convert k to units of 1/Mpc
        if h_units:
            k = k*self.ba.h

        # Allocate an array of P(k,z[...]) values
        Pk_array = np.empty_like(z_array)

        # Choose whether to use .pk() or .pk_lin()
        # The linear pk is in .pk_lin if nonlinear corrections have been computed, in .pk otherwise
        # The non-linear pk is in .pk if nonlinear corrections have been computed
        if nonlinear == False:
            if self.fo.method == self.fo.nl_none:
                use_pk_lin = False
            else:
                use_pk_lin = True
        else:
            if self.fo.method == self.fo.nl_none:
                raise CosmoSevereError("You asked for the scale-dependent growth factor of non-linear matter fluctuations, but you did not ask for non-linear calculations at all")
            else:
                use_pk_lin = False

        # Get P(k,z) and array P(k,z[...])
        Pk = self.get_pk_all(k, z, nonlinear = not use_pk_lin, cdmbar=False)
        for iz, zval in enumerate(z_array):
            Pk_array[iz] = self.get_pk_all(k, zval, nonlinear = not use_pk_lin, cdmbar=False)

        # Compute derivative (d ln P / d ln z)
        dPkdz = UnivariateSpline(z_array,Pk_array,s=0).derivative()(z)

        # Compute growth factor f
        f = -0.5*(1+z)*dPkdz/Pk

        return f

    def scale_dependent_growth_factor_f_cb(self, k, z, h_units=False, nonlinear=False):
        """
        Return the scale-dependent growth rate of CDM+baryon at z

        Return the scale-dependent growth rate for CDM+baryon perturbations (dimensionless):

        f(k,z) = (d ln delta_cb / d ln a)

        The growth rate is actually inferred from the matter power
        spectrum rather than from the delta_cb perturbation, as:

        f(k,z)= 1/2 * [d ln P_cb(k,a) / d ln a] = - 0.5 * (1+z) * [d ln P_cb(k,z) / d z]

        where P_cb(k,z) is the CDM+baryon power spectrum. This is
        evaluated using a numerical derivative computed with the
        function UnivariateSpline of the module scipy.interpolate
        (with option s=0 in UnivariateSpline).

        If h_units = False (default), k is in unit of 1/Mpc.
        If h_units = True, k is in unit of h/Mpc.

        If nonlinear=False (default), estimate f from the linear power spectrum.
        If nonlinear=True, estimate f from the non-linear power spectrum.

        This function requires that the 'ouput' field contains at
        least 'mPk'. It also requires that the user asks for P(k,z) at redshifts
        larger than 0, or sets 'z_max_pk' to a non-zero value.

        Parameters
        ----------
        k : float
            Wavenumber
        z : float
            Redshift
        h_units : bool, optional
            Whether to pass k in units of h/Mpc instead of 1/Mpc
        nonlinear : bool, optional
            Whether to compute f from the non-linear power spectrum instead of the linear one

        Returns
        -------
        f : float
            Scale-dependent growth rate f_cb(k,z)
        """
        self.compute(["fourier"])

        # build array of z values at wich P_cb(k,z) was pre-computed by class (for numerical derivative)
        # check that P_cb(k,z) was stored at different zs
        if self.fo.ln_tau_size > 1:
            # check that input z is in stored range
            z_max = self.z_of_tau(np.exp(self.fo.ln_tau[0]))
            if (z<0) or (z>z_max):
                raise CosmoSevereError("You asked for f_cb(k,z) at a redshift %e outside of the computed range [0,%e]"%(z,z_max))
            # create array of zs in growing z order (decreasing tau order)
            z_array = np.empty(self.fo.ln_tau_size)
            # first redshift is exactly zero
            z_array[0]=0.
            # next values can be inferred from ln_tau table
            if (self.fo.ln_tau_size>1):
                fo_ln_tau = self.fo.ln_tau
                for i in range(1,self.fo.ln_tau_size):
                    z_array[i] = self.z_of_tau(np.exp(fo_ln_tau[self.fo.ln_tau_size-1-i]))
        else:
            raise CosmoSevereError("You asked for the scale-dependent growth factor: this requires numerical derivation of P(k,z) w.r.t z, and thus passing a non-zero input parameter z_max_pk")

        # if needed, convert k to units of 1/Mpc
        if h_units:
            k = k*self.ba.h

        # Allocate an array of P(k,z[...]) values
        Pk_array = np.empty_like(z_array)

        # Choose whether to use .pk() or .pk_lin()
        # The linear pk is in .pk_lin if nonlinear corrections have been computed, in .pk otherwise
        # The non-linear pk is in .pk if nonlinear corrections have been computed
        if nonlinear == False:
            if self.fo.method == self.fo.nl_none:
                use_pk_lin = False
            else:
                use_pk_lin = True
        else:
            if self.fo.method == self.fo.nl_none:
                raise CosmoSevereError("You asked for the scale-dependent growth factor of non-linear matter fluctuations, but you did not ask for non-linear calculations at all")
            else:
                use_pk_lin = False

        # Get P(k,z) and array P(k,z[...])
        Pk = self.get_pk_all(k, z, nonlinear = not use_pk_lin, cdmbar=True)
        for iz, zval in enumerate(z_array):
            Pk_array[iz] = self.get_pk_all(k, zval, nonlinear = not use_pk_lin, cdmbar=True)

        # Compute derivative (d ln P / d ln z)
        dPkdz = UnivariateSpline(z_array,Pk_array,s=0).derivative()(z)

        # Compute growth factor f
        f = -0.5*(1+z)*dPkdz/Pk

        return f

    def scale_dependent_growth_factor_D(self, k, z, h_units=False, nonlinear=False):
        """
        Return the scale-dependent growth factor of total matter at z

        Return the scale-dependent growth factor D for total matter perturbations (dimensionless).

        The growth factor is actually inferred from the matter power
        spectrum rather than from the delta_m perturbation, as:

        D(k,z) = sqrt[ P_m(k,z)/P_m(k,0) ]

        where P_m(k,z) is the total matter power spectrum.

        If h_units = False (default), k is in unit of 1/Mpc.
        If h_units = True, k is in unit of h/Mpc.

        If nonlinear=False (default), estimate f from the linear power spectrum.
        If nonlinear=True, estimate f from the non-linear power spectrum.

        This function requires that the 'ouput' field contains at least 'mPk'.

        Parameters
        ----------
        k : float
            Wavenumber
        z : float
            Redshift
        h_units : bool, optional
            Whether to pass k in units of h/Mpc instead of 1/Mpc
        nonlinear : bool, optional
            Whether to compute f from the non-linear power spectrum instead of the linear one

        Returns
        -------
        D : float
            Scale-dependent growth factor D(k,z)
        """
        self.compute(["fourier"])

        # if needed, convert k to units of 1/Mpc
        if h_units:
            k = k*self.ba.h

        # Sanity check
        if (nonlinear == True) and (self.fo.method == self.fo.nl_none):
            raise CosmoSevereError("You asked for the scale-dependent growth factor of non-linear matter fluctuations, but you did not ask for non-linear calculations at all")

        # Get P(k,z) and P(k,0)
        Pk = self.get_pk_all(k, z, nonlinear = nonlinear, cdmbar=False)
        Pk0 = self.get_pk_all(k, 0, nonlinear = nonlinear, cdmbar=False)

        # Compute growth factor f
        D = np.sqrt(Pk/Pk0)

        return D

    def scale_dependent_growth_factor_D_cb(self, k, z, h_units=False, nonlinear=False):
        """
        Return the scale-dependent growth factor of CDM+baryon at z

        Return the scale-dependent growth factor D_cb for CDM+baryon perturbations (dimensionless).

        The growth factor is actually inferred from the matter power
        spectrum rather than from the delta_m perturbation, as:

        D_cb(k,z) = sqrt[ P_cb(k,z)/P_cb(k,0) ]

        where P_cb(k,z) is the total matter power spectrum.

        If h_units = False (default), k is in unit of 1/Mpc.
        If h_units = True, k is in unit of h/Mpc.

        If nonlinear=False (default), estimate f from the linear power spectrum.
        If nonlinear=True, estimate f from the non-linear power spectrum.

        This function requires that the 'ouput' field contains at least 'mPk'.

        Parameters
        ----------
        k : float
            Wavenumber
        z : float
            Redshift
        h_units : bool, optional
            Whether to pass k in units of h/Mpc instead of 1/Mpc
        nonlinear : bool, optional
            Whether to compute f from the non-linear power spectrum instead of the linear one

        Returns
        -------
        D_cb : float
            Scale-dependent growth factor D_cb(k,z)
        """
        self.compute(["fourier"])

        # if needed, convert k to units of 1/Mpc
        if h_units:
            k = k*self.ba.h

        # Sanity check
        if (nonlinear == True) and (self.fo.method == self.fo.nl_none):
            raise CosmoSevereError("You asked for the scale-dependent growth factor of non-linear matter fluctuations, but you did not ask for non-linear calculations at all")

        # Get P_cb(k,z) and P_cb(k,0)
        Pk_cb = self.get_pk_all(k, z, nonlinear = nonlinear, cdmbar=True)
        Pk0_cb = self.get_pk_all(k, 0, nonlinear = nonlinear, cdmbar=True)

        # Compute growth factor f
        D_cb = np.sqrt(Pk_cb/Pk0_cb)

        return D_cb

    # gives f(z)*sigma8(z) where f(z) is the scale-independent growth factor
    def scale_independent_f_sigma8(self, z):
        """
        Return sigma8 * f(z)

        Return the scale-independent growth rate f(z) multiplied by
        sigma8(z) (dimensionless). The scale-independent growth rate
        f(z) is inferred from the scale-independent growth factor
        D(z), itself obtained by solving a background equation.

        Parameters
        ----------
        z : float
            Redshift (single value or array)

        Returns
        -------
        scale_independent_f_sigma8 : float
            f(z)*sigma8(z) (single value or array)
        """
        return self.scale_independent_growth_factor_f(z)*self.sigma(8,z,h_units=True)

    def effective_f_sigma8(self, z, z_step=0.1):
        """
        Return sigma8(z) * f(k,z) estimated near k = 8 h/Mpc

        Return the growth rate f(k,z) estimated near k = 8 h/Mpc and multiplied by
        sigma8(z) (dimensionless). The product is actually directly inferred from sigma(R,z) as:

        sigma8(z) * f(k=8h/Mpc,z) = d sigma8 / d ln a = - (d sigma8 / dz)*(1+z)

        In the general case the quantity (d sigma8 / dz) is inferred
        from the two-sided finite difference between z+z_step and
        z-z_step. For z < z_step the step is reduced progressively
        down to z_step/10 while sticking to a double-sided
        derivative. For z< z_step/10 a single-sided derivative is used
        instead. (default: z_step=0.1)

        The input z can be a single value or an array of values. The
        output has the same shape.

        Parameters
        ----------
        z : float
            Redshift (single value or array)
        z_step : float, optional
            Step in redshift space for the finite difference method

        Returns
        -------
        effective_f_sigma8 : float
            sigma8(z) * f(k=8 h/Mpc,z) (single value or array)
        """

        # we need d sigma8/d ln a = - (d sigma8/dz)*(1+z)
        if hasattr(z, "__len__"):
            out_array = np.empty_like(z,dtype=np.float64)
            for iz, redshift in enumerate(z):
                out_array[iz] = self.effective_f_sigma8(redshift, z_step=z_step)
            return out_array

        # if possible, use two-sided derivative with default value of z_step
        if z >= z_step:
            return (self.sigma(8,z-z_step,h_units=True)-self.sigma(8,z+z_step,h_units=True))/(2.*z_step)*(1+z)
        else:
            # if z is between z_step/10 and z_step, reduce z_step to z, and then stick to two-sided derivative
            if (z > z_step/10.):
                z_step = z
                return (self.sigma(8,z-z_step,h_units=True)-self.sigma(8,z+z_step,h_units=True))/(2.*z_step)*(1+z)
            # if z is between 0 and z_step/10, use single-sided derivative with z_step/10
            else:
                z_step /=10
                return (self.sigma(8,z,h_units=True)-self.sigma(8,z+z_step,h_units=True))/z_step*(1+z)

    def effective_f_sigma8_spline(self, z, Nz=20):
        """
        Return sigma8(z) * f(k,z) estimated near k = 8 h/Mpc

        Return the growth rate f(k,z) estimated near k = 8 h/Mpc and multiplied by
        sigma8(z) (dimensionless). The product is actually directly inferred from sigma(R,z) as:

        sigma8(z) * f(k=8h/Mpc,z) = d sigma8 / d ln a = - (d sigma8 / dz)*(1+z)

        The derivative is inferred from a cubic spline method with Nz
        points, using the CubicSpline().derivative() method of the
        scipy.interpolate module (Nz=20 by default).

        The input z can be a single value or an array of values. The
        output has the same shape.

        Parameters
        ----------
        z : float
            Redshift (single value or array)
        Nz : float, optional
            Number of samples for the spline method

        Returns
        -------
        effective_f_sigma8 : float
            sigma8(z) * f(k=8 h/Mpc,z) (single value or array)
        """
        self.compute(["fourier"])

        if hasattr(z, "__len__"):
            out_array = np.empty_like(z,dtype=np.float64)
            for iz, redshift in enumerate(z):
                out_array[iz] = self.effective_f_sigma8_spline(redshift, Nz=Nz)
            return out_array

        # we need d sigma8/d ln a = - (d sigma8/dz)*(1+z)
        if self.fo.ln_tau_size>0:
            z_max = self.z_of_tau(np.exp(self.fo.ln_tau[0]))
        else:
            z_max = 0

        if (z<0) or (z>z_max):
            raise CosmoSevereError("You asked for effective_f_sigma8 at a redshift %e outside of the computed range [0,%e]"%(z,z_max))

        if (z<0.1):
            z_array = np.linspace(0, 0.2, num = Nz)
        elif (z<z_max-0.1):
            z_array = np.linspace(z-0.1, z+0.1, num = Nz)
        else:
            z_array = np.linspace(z_max-0.2, z_max, num = Nz)

        sig8_array = self.sigma(8,z_array,h_units=True)
        return -CubicSpline(z_array,sig8_array).derivative()(z)*(1+z)

    def z_of_tau(self, tau):
        """
        Return the redshift corresponding to a given conformal time.

        Return the redshift z (units of Mpc) corresponding to a given conformal time tau (units of Mpc).
        The user can pass a single tau or an array of tau. The shape of the output z is set accordingly.

        Parameters
        ----------
        tau : float
            Conformal time (single value or array)

        Returns
        -------
        z : float
            Redshift (single value or array)
        """
        self.compute(["background"])
        tauarr = np.atleast_1d(tau).astype(np.float64)

        z = np.empty_like(tauarr)
        for itau, tauval in enumerate(tauarr):
            last_index, array_pvecback = self.ba.background_at_tau(tauval, self.ba.long_info, self.ba.inter_normal)
            z[itau] = 1./array_pvecback[self.ba.index_bg_a]-1.

        return (z[0] if np.isscalar(tau) else z)

    def Hubble(self, z):
        """
        Return Hubble(z)

        Return the Hubble rate H(z) - more precisely, the inverse Hubble radius H(z)/c (units 1/Mpc).
        The user can pass a single z or an array of z. The shape of the output z is set accordingly.

        Parameters
        ----------
        z : float
            Redshift single value or array)

        Returns
        -------
        H : float
            Hubble rate (single value or array)
        """
        self.compute(["background"])
        zarr = np.atleast_1d(z).astype(np.float64)
        H = np.empty_like(zarr)

        for iz, redshift in enumerate(zarr):
            last_index, array_pvecback = self.ba.background_at_z(redshift, self.ba.long_info, self.ba.inter_normal)
            H[iz] = array_pvecback[self.ba.index_bg_H]

        return (H[0] if np.isscalar(z) else H)

    def Om_m(self, z):
        """
        Return the fractional density Omega of matter at z

        Return the fractional density Omega(z) of total matter at redshift z (dimensionless).
        The user can pass a single z or an array of z. The shape of the output is set accordingly.

        Parameters
        ----------
        z : float
            Redshift single value or array)

        Returns
        -------
        Om_m : float
            Omega_m(z) (single value or array)
        """
        self.compute(["background"])
        zarr = np.atleast_1d(z).astype(np.float64)
        Om_m = np.empty_like(zarr)

        for iz, redshift in enumerate(zarr):
            last_index, array_pvecback = self.ba.background_at_z(redshift, self.ba.long_info, self.ba.inter_normal)
            Om_m[iz] = array_pvecback[self.ba.index_bg_Omega_m]

        return (Om_m[0] if np.isscalar(z) else Om_m)

    def Om_b(self, z):
        """
        Return the fractional density Omega of baryons at z

        Return the fractional density Omega(z) of baryons at redshift z (dimensionless).
        The user can pass a single z or an array of z. The shape of the output is set accordingly.

        Parameters
        ----------
        z : float
            Redshift (single value or array)

        Returns
        -------
        Om_b : float
            Omega_b(z) (single value or array)
        """
        self.compute(["background"])
        zarr = np.atleast_1d(z).astype(np.float64)
        Om_b = np.empty_like(zarr)

        for iz, redshift in enumerate(zarr):
            last_index, array_pvecback = self.ba.background_at_z(redshift, self.ba.long_info, self.ba.inter_normal)
            Om_b[iz] = array_pvecback[self.ba.index_bg_rho_b]/array_pvecback[self.ba.index_bg_rho_crit]

        return (Om_b[0] if np.isscalar(z) else Om_b)

    def Om_cdm(self, z):
        """
        Return the fractional density Omega of CDM at z

        Return the fractional density Omega(z) of CDM at redshift z (dimensionless).
        The user can pass a single z or an array of z. The shape of the output is set accordingly.

        Parameters
        ----------
        z : float
            Redshift (single value or array)

        Returns
        -------
        Om_cdm : float
            Omega_cdm(z) (single value or array)
        """
        self.compute(["background"])

        zarr = np.atleast_1d(z).astype(np.float64)
        Om_cdm = np.zeros_like(zarr)

        if self.ba.has_cdm == True:
            for iz, redshift in enumerate(zarr):
                last_index, array_pvecback = self.ba.background_at_z(redshift, self.ba.long_info, self.ba.inter_normal)
                Om_cdm[iz] = array_pvecback[self.ba.index_bg_rho_cdm]/array_pvecback[self.ba.index_bg_rho_crit]

        return (Om_cdm[0] if np.isscalar(z) else Om_cdm)

    def Om_ncdm(self, z):
        """
        Return the fractional density Omega of non-cold dark matter at z

        Return the fractional density Omega(z) of non-cold dark matter at redshift z (dimensionless).
        The user can pass a single z or an array of z. The shape of the output is set accordingly.

        Parameters
        ----------
        z : float
            Redshift (single value or array)

        Returns
        -------
        Om_ncdm : float
            Omega_ncdm(z) (single value or array)
        """
        self.compute(["background"])

        zarr = np.atleast_1d(z).astype(np.float64)
        Om_ncdm = np.zeros_like(zarr)

        if self.ba.has_ncdm == True:
            for iz, redshift in enumerate(zarr):
                last_index, array_pvecback = self.ba.background_at_z(redshift, self.ba.long_info, self.ba.inter_normal)
                rho_ncdm = 0.
                for n in range(self.ba.N_ncdm):
                    rho_ncdm += array_pvecback[self.ba.index_bg_rho_ncdm1+n]
                Om_ncdm[iz] = rho_ncdm/array_pvecback[self.ba.index_bg_rho_crit]

        return (Om_ncdm[0] if np.isscalar(z) else Om_ncdm)

    def ionization_fraction(self, z):
        """
        Return the electron ionization fraction x_e(z)

        Return the electron ionization fraction x_e (dimensionless)
        for a given redshift z. CLASS sticks to the standard
        definition x_e = n_free_electrons / n_H, such that x_e can be
        bigger than one due to Helium.
        The user can pass a single z or an array of z. The shape of the output is set accordingly.

        Parameters
        ----------
        z : float
            Redshift (single value or array)

        Returns
        -------
        xe : float
            Electron ionization fraction (single value or array)
        """
        self.compute(["thermodynamics"])
        zarr = np.atleast_1d(z).astype(np.float64)
        xe = np.empty_like(zarr)

        for iz, redshift in enumerate(zarr):
            last_index, array_pvecback = self.ba.background_at_z(redshift, self.ba.long_info, self.ba.inter_normal)
            last_index, array_pvecthermo = self.th.thermodynamics_at_z(redshift, self.th.inter_normal, array_pvecback)
            xe[iz] = array_pvecthermo[self.th.index_th_xe]

        return (xe[0] if np.isscalar(z) else xe)

    def baryon_temperature(self, z):
        """
        Return the baryon temperature T_b(z)

        Return the baryon temperature T_b (units of K) for a given redshift z.
        The user can pass a single z or an array of z. The shape of the output is set accordingly.

        Parameters
        ----------
        z : float
            Redshift (single value or array)

        Returns
        -------
        Tb : float
            Baryon temperature (single value or array)
        """
        self.compute(["thermodynamics"])
        zarr = np.atleast_1d(z).astype(np.float64)
        Tb = np.empty_like(zarr)

        for iz, redshift in enumerate(zarr):
            last_index, array_pvecback = self.ba.background_at_z(redshift, self.ba.long_info, self.ba.inter_normal)
            last_index, array_pvecthermo = self.th.thermodynamics_at_z(redshift, self.th.inter_normal, array_pvecback)
            Tb[iz] = array_pvecthermo[self.th.index_th_Tb]

        return (Tb[0] if np.isscalar(z) else Tb)

    def get_background(self):
        """
        Return all background quantities

        Return a dictionary of background quantities at all times.
        The name and list of quantities in the returned dictionary are
        defined in CLASS, in background_output_titles() and
        background_output_data(). The keys of the dictionary refer to
        redshift 'z', proper time 'proper time [Gyr]', conformal time
        'conf. time [Mpc]', and many quantities such as the Hubble
        rate, distances, densities, pressures, or growth factors. For
        each key, the dictionary contains an array of values
        corresponding to each sampled value of time.

        This function works for whatever request in the 'output'
        field, and even if 'output' was not passed or left blank.

        Parameters
        ----------
        None

        Returns
        -------
        background : dict
            Dictionary of all background quantities at each time
        """
        self.compute(["background"])
        titles = self.ba.background_output_titles()
        data = self.ba.background_output_data()

        tmp = bytes(titles)
        tmp = str(tmp.decode())
        names = tmp.split("\t")[:-1]
        number_of_titles = len(names)
        timesteps = self.ba.bt_size

        background = {}
        for i in range(number_of_titles):
            background[names[i]] = np.zeros(timesteps, dtype=np.double)
            for index in range(timesteps):
                background[names[i]][index] = data[index*number_of_titles+i]

        return background

    def get_thermodynamics(self):
        """
        Return all thermodynamics quantities

        Return a dictionary of thermodynbamics quantities at all
        times.  The name and list of quantities in the returned
        dictionary are defined in CLASS, in
        thermodynamics_output_titles() and
        thermodynamics_output_data(). The keys of the dictionary
        refer to the scale factor 'scale factor a', redshift 'z',
        conformal time 'conf. time [Mpc]', and many quantities such as
        the electron ionization fraction, scattering rates,
        temperatures, etc. For each key, the dictionary contains an
        array of values corresponding to each sampled value of time.

        This function works for whatever request in the 'output'
        field, and even if 'output' was not passed or left blank.

        Parameters
        ----------
        None

        Returns
        -------
        thermodynamics : dict
            Dictionary of all thermodynamics quantities at each time
        """
        self.compute(["thermodynamics"])
        titles = self.th.thermodynamics_output_titles()
        data = self.th.thermodynamics_output_data()

        tmp = bytes(titles)
        tmp = str(tmp.decode())
        names = tmp.split("\t")[:-1]
        number_of_titles = len(names)
        timesteps = self.th.tt_size

        thermodynamics = {}
        for i in range(number_of_titles):
            thermodynamics[names[i]] = np.zeros(timesteps, dtype=np.double)
            for index in range(timesteps):
                thermodynamics[names[i]][index] = data[index*number_of_titles+i]

        return thermodynamics

    def get_primordial(self):
        """
        Return primordial spectra

        Return the primordial scalar spectrum, and possibly the
        primordial tensor spectrum if 'modes' includes 't'.  The name
        and list of quantities in the returned dictionary are defined
        in CLASS, in primordial_output_titles() and
        primordial_output_data().  The keys are 'k [1/Mpc]',
        'P_scalar(k)' and possibly 'P_tensor(k)'. For each key, the
        dictionary contains an array of values corresponding to each
        sampled wavenumber.

        This function requires that 'output' is set to something, e.g. 'tCl' or 'mPk'.

        Parameters
        ----------
        None

        Returns
        -------
        primordial : dict
            Dictionary of primordial spectra at each wavenumber
        """
        self.compute(["primordial"])
        titles = self.pm.primordial_output_titles()
        data = self.pm.primordial_output_data()

        tmp = bytes(titles)
        tmp = str(tmp.decode())
        names = tmp.split("\t")[:-1]
        number_of_titles = len(names)
        timesteps = self.pm.lnk_size

        primordial = {}
        for i in range(number_of_titles):
            primordial[names[i]] = np.zeros(timesteps, dtype=np.double)
            for index in range(timesteps):
                primordial[names[i]][index] = data[index*number_of_titles+i]

        return primordial

    def get_perturbations(self, return_copy=True):
        """
        Return transfer function evolution for selected wavenumbers

        Return an array of dictionaries of transfer functions at all
        times (dimensionless). There is one dictionary for each
        requested mode in the list 'scalars', 'vectors', tensors', and
        for each wavenumbers requested by the user with the input
        parameter 'k_output_values' (units of 1/Mpc). For instance,
        perturbations['scalars'][0] could be one of the dictionaries.

        For each requested mode and wavenumber, the name and list of
        quantities in the returned dictionary are defined in CLASS, in
        perturbations_output_titles() and perturbations_output_data(),
        sticking to the 'class' format. The keys of the dictionary
        refer to wavnumbers 'k (h/Mpc)', density fluctuations 'd_g',
        etc., velocity perturbations 't_g', etc., and metric
        perturbations. For each key, the dictionary contains an array
        of values corresponding to each sampled value of time. An
        example of such array would be:

        perturbations['scalars'][0]['d_g'].

        Do not enable 'return_copy=False' unless you know exactly what
        you are doing.  This will mean that you get access to the
        direct C pointers inside CLASS.  That also means that if CLASS
        is deallocated, your perturbations array will become invalid.

        This function requires setting 'output' to somethings, for instance 'tCl' or 'mPk'.

        Parameters
        ----------
        return_copy : bool, optional
            Whether to return an exact copy of a memory area defined by C pointers inside CLASS

        Returns
        -------
        perturbations : dict
            Array of dictionaries of all transfer functions at each time
        """
        self.compute(["perturbations"])

        perturbations = {}

        if self.pt.k_output_values_num < 1:
            return perturbations

        # Doing the exact same thing 3 times, for scalar, vector and tensor. Sorry
        # for copy-and-paste here, but I don't know what else to do.
        for mode in ['scalar','vector','tensor']:
            if mode=='scalar' and self.pt.has_scalars:
                thetitles = bytes(self.pt.scalar_titles)
                thedata = self.pt.scalar_perturbations_data
                thesizes = self.pt.size_scalar_perturbation_data
            elif mode=='vector' and self.pt.has_vectors:
                thetitles = bytes(self.pt.vector_titles)
                thedata = self.pt.vector_perturbations_data
                thesizes = self.pt.size_vector_perturbation_data
            elif mode=='tensor' and self.pt.has_tensors:
                thetitles = bytes(self.pt.tensor_titles)
                thedata = self.pt.tensor_perturbations_data
                thesizes = self.pt.size_tensor_perturbation_data
            else:
                continue

            thetitles = str(thetitles.decode())
            names = thetitles.split("\t")[:-1]
            number_of_titles = len(names)
            tmparray = []
            if number_of_titles != 0:
                for j in range(self.pt.k_output_values_num):
                    # check if thesizes[j] is an integer multiple of number_of_titles
                    if thesizes[j] % number_of_titles != 0:
                        raise RuntimeError(
                            f"scalar_perturbations_data[{j}] has {thesizes[j]} elements, "
                            f"which is not divisible by number_of_titles={number_of_titles}"
                        )

                    timesteps = thesizes[j]//number_of_titles
                    tmpdict={}
                    data_mv = np.reshape(thedata[j][:thesizes[j]], (timesteps, number_of_titles))
                    for i in range(number_of_titles):
                        tmpdict[names[i]] = (np.asarray(data_mv[:,i]).copy() if return_copy else np.asarray(data_mv[:,i]))
                    tmparray.append(tmpdict)
            perturbations[mode] = tmparray

        return perturbations

    def get_transfer(self, z=0., output_format='class', mode='scalar'):
        """
        Return the transfer functions at z

        Return a dictionary of transfer functions at all wavenumbers
        and at redshift z, for the scalar modes (default) or the vector
        modes. Within a mode, the dictionary is organised by initial
        condition suffix if more than one initial condition was
        requested (e.g. through 'ic' for scalars or 'ic_v' for vectors).
        The name and list
        of quantities in the returned dictionary are defined in CLASS,
        in perturbations_output_titles() and
        perturbations_output_data(), using either the 'class' format
        (default) or 'camb' format. The keys of the dictionary refer
        to wavenumbers 'k (h/Mpc)', and in 'class' format, to density
        fluctuations 'd_g', etc., velocity perturbations 't_g', etc.,
        and metric perturbations. In 'camb' format, besides
        wavenumbers 'k (h/Mpc)', the returned transfer functions are
        '-T_g/k2', etc.  For each key, the dictionary contains an
        array of values corresponding to each sampled value of
        wavenumber.

        This function works if 'output' contains at least 'mTk' for
        density transfer function, 'vTk' for (scalar) velocity transfer
        functions, and/or 'wTk' for vector velocity transfer functions.
        To get the transfer functions at some z>0, the user
        must set 'z_pk' or 'z_max_pk' to a value equal or bigger to
        the requested one.

        Parameters
        ----------
        z : float, optional
            Redshift (0 by default)

        output_format : str, optional
            Output format, one of 'class' (default) or 'camb'

        mode : str, optional
            'scalar' (default) or 'vector' for the transfer functions of
            that mode only, or 'all' for a dictionary {'scalar': {...},
            'vector': {...}} with each mode requested through 'modes'

        Returns
        -------
        transfers : dict
            Dictionary of the transfer functions at each wavenumber
        """
        self.compute(["transfer"])

        if mode not in ('scalar', 'vector', 'all'):
            raise CosmoSevereError(f"Invalid mode '{mode}': use 'scalar', 'vector' or 'all'")

        transfers = {}

        if (not self.pt.has_density_transfers) and (not self.pt.has_velocity_transfers) and (not self.pt.has_vector_velocity_transfers):
            return transfers

        if output_format not in ("class", "camb"):
            raise CosmoSevereError(f"Invalid output format, you have: {output_format}")

        # transfer functions are only defined for scalar and vector modes (not tensors)
        for md_name in ['scalar', 'vector']:
            if md_name == 'scalar' and self.pt.has_scalars:
                index_md = self.pt.index_md_scalars
            elif md_name == 'vector' and self.pt.has_vectors:
                index_md = self.pt.index_md_vectors
            else:
                continue

            # check name and number of transfer functions computed by CLASS
            if output_format == "class":
                titles = self.pt.perturbations_output_titles_class_format(index_md)
            else:
                titles = self.pt.perturbations_output_titles_camb_format(index_md)

            tmp = bytes(titles)
            tmp = str(tmp.decode())
            names = tmp.split("\t")[:-1]
            number_of_titles = len(names)
            timesteps = self.pt.k_size[index_md]
            size_ic_data = timesteps*number_of_titles
            ic_num = self.pt.ic_size[index_md]

            if output_format == "class":
                data = self.pt.perturbations_output_data_at_z_class_format(index_md, z)
            else:
                data = self.pt.perturbations_output_data_at_z_camb_format(index_md, z)

            mode_transfers = {}

            for index_ic in range(ic_num):
                string_first_line, string_ic_suffix = self.pt.perturbations_output_firstline_and_ic_suffix(index_md, index_ic)
                ic_key = bytes(string_ic_suffix)

                tmpdict = {}
                block = np.asarray(data[index_ic*size_ic_data:(index_ic+1)*size_ic_data]).reshape(timesteps, number_of_titles)
                for i in range(number_of_titles):
                    tmpdict[names[i]] = block[:, i].copy()

                if ic_num==1:
                    mode_transfers = tmpdict
                else:
                    mode_transfers[ic_key] = tmpdict

            transfers[md_name] = mode_transfers

        if mode == 'all':
            return transfers
        return transfers.get(mode, {})

    def get_current_derived_parameters(self, names):
        """
        Return a dictionary of numbers computed internally by CLASS

        Return a dictionary containing an entry for each of the names defined in the input list 'names'. These names have to match the list defined inside this function, that is, belong to the list: 'h', 'H0' (units of km/s/Mpc), 'Omega0_lambda', 'Omega_Lambda', 'Omega0_fld', 'age' (units of Gyr), 'conformal_age' (units of Mpc), 'm_ncdm_in_eV' (units of eV), 'm_ncdm_tot' (units of eV), 'Neff', 'Omega_m', 'omega_m', 'xi_idr', 'N_dg', 'Gamma_0_nadm', 'a_dark', 'tau_reio', 'z_reio', 'z_rec', 'tau_rec' (units of Mpc), 'rs_rec' (units of Mpc), 'rs_rec_h' (units of Mpc/h), 'ds_rec' (units of Mpc), 'ds_rec_h' (units of Mpc/h), 'ra_rec' (units of Mpc), 'ra_rec_h' (units of Mpc/h), 'da_rec'(units of Mpc), 'da_rec_h' (units of Mpc/h), 'z_star', 'tau_star' (units of Mpc), 'rs_star' (units of Mpc), 'ds_star' (units of Mpc), 'ra_star' (units of Mpc), 'da_star' (units of Mpc), 'rd_star' (units of Mpc), 'z_d', 'tau_d' (units of Mpc), 'ds_d' (units of Mpc), 'ds_d_h' (units of Mpc/h), 'rs_d' (units of Mpc), 'rs_d_h' (units of Mpc/h), 'conf_time_reio' (units of Mpc), '100*theta_s', '100*theta_star', 'theta_s_100', 'theta_star_100', 'YHe', 'n_e', 'A_s', 'ln10^{10}A_s', 'ln_A_s_1e10', 'n_s', 'alpha_s', 'beta_s', 'r', 'r_0002', 'n_t', 'alpha_t', 'V_0', 'V_1', 'V_2', 'V_3', 'V_4', 'epsilon_V', 'eta_V', 'ksi_V^2', 'exp_m_2_tau_As', 'phi_min', 'phi_max', 'sigma8', 'sigma8_cb', 'k_eq' (units of 1/Mpc), 'a_eq', 'z_eq', 'H_eq' (units of 1/Mpc), 'tau_eq' (units of Mpc), 'g_sd', 'y_sd', 'mu_sd'.

        For instance, to get the age of the universe in Gyr and the Hubble parameter in km/s/Mpc, the user may call .get_current_derived_parameters(['age','H0']), store the result in a dictionary 'derived', and retrieve these values as age=derived['age'] and H0=derived['H0'].

        Parameters
        ----------
        names : str list
            Names defined inside this function, associated to quantities computed internally by CLASS

        Returns
        -------
        derived : dict
            Dictionary whose keys are the input names, and whose values are numbers extracted from the CLASS structures
        """
        if type(names) != type([]):
            raise TypeError("Deprecated")

        self.compute(["thermodynamics"])



        derived = {}
        for name in names:
            if name == 'h':
                value = self.ba.h
            elif name == 'H0':
                value = self.ba.h*100
            elif name == 'Omega0_lambda' or name == 'Omega_Lambda':
                value = self.ba.Omega0_lambda
            elif name == 'Omega0_fld':
                value = self.ba.Omega0_fld
            elif name == 'age':
                value = self.ba.age
            elif name == 'conformal_age':
                value = self.ba.conformal_age
            elif name == 'm_ncdm_in_eV':
                value = self.ba.m_ncdm_in_eV[0]
            elif name == 'm_ncdm_tot':
                value = self.ba.Omega0_ncdm_tot*self.ba.h*self.ba.h*93.14
            elif name == 'Neff':
                value = self.ba.Neff
            elif name == 'Omega_m':
                value = self.ba.Omega0_m
            elif name == 'omega_m':
                value = self.ba.Omega0_m*self.ba.h**2
            elif name == 'xi_idr':
                value = self.ba.T_idr/self.ba.T_cmb
            elif name == 'N_dg':
                value = self.ba.Omega0_idr/self.ba.Omega0_g*8./7.*pow(11./4.,4./3.)
            elif name == 'Gamma_0_nadm':
                value = self.th.a_idm_dr*(4./3.)*(self.ba.h*self.ba.h*self.ba.Omega0_idr)
            elif name == 'a_dark':
                value = self.th.a_idm_dr
            elif name == 'tau_reio':
                value = self.th.tau_reio
            elif name == 'z_reio':
                value = self.th.z_reio
            elif name == 'z_rec':
                value = self.th.z_rec
            elif name == 'tau_rec':
                value = self.th.tau_rec
            elif name == 'rs_rec':
                value = self.th.rs_rec
            elif name == 'rs_rec_h':
                value = self.th.rs_rec*self.ba.h
            elif name == 'ds_rec':
                value = self.th.ds_rec
            elif name == 'ds_rec_h':
                value = self.th.ds_rec*self.ba.h
            elif name == 'ra_rec':
                value = self.th.da_rec*(1.+self.th.z_rec)
            elif name == 'ra_rec_h':
                value = self.th.da_rec*(1.+self.th.z_rec)*self.ba.h
            elif name == 'da_rec':
                value = self.th.da_rec
            elif name == 'da_rec_h':
                value = self.th.da_rec*self.ba.h
            elif name == 'z_star':
                value = self.th.z_star
            elif name == 'tau_star':
                value = self.th.tau_star
            elif name == 'rs_star':
                value = self.th.rs_star
            elif name == 'ds_star':
                value = self.th.ds_star
            elif name == 'ra_star':
                value = self.th.ra_star
            elif name == 'da_star':
                value = self.th.da_star
            elif name == 'rd_star':
                value = self.th.rd_star
            elif name == 'z_d':
                value = self.th.z_d
            elif name == 'tau_d':
                value = self.th.tau_d
            elif name == 'ds_d':
                value = self.th.ds_d
            elif name == 'ds_d_h':
                value = self.th.ds_d*self.ba.h
            elif name == 'rs_d':
                value = self.th.rs_d
            elif name == 'rs_d_h':
                value = self.th.rs_d*self.ba.h
            elif name == 'conf_time_reio':
                value = self.th.conf_time_reio
            elif name == '100*theta_s':
                value = 100.*self.th.rs_rec/self.th.da_rec/(1.+self.th.z_rec)
            elif name == '100*theta_star':
                value = 100.*self.th.rs_star/self.th.da_star/(1.+self.th.z_star)
            elif name == 'theta_s_100':
                value = 100.*self.th.rs_rec/self.th.da_rec/(1.+self.th.z_rec)
            elif name == 'theta_star_100':
                value = 100.*self.th.rs_star/self.th.da_star/(1.+self.th.z_star)
            elif name == 'YHe':
                value = self.th.YHe
            elif name == 'n_e':
                value = self.th.n_e
            elif name == 'A_s':
                value = self.pm.A_s
            elif name == 'ln10^{10}A_s':
                value = np.log(1.e10*self.pm.A_s)
            elif name == 'ln_A_s_1e10':
                value = np.log(1.e10*self.pm.A_s)
            elif name == 'n_s':
                value = self.pm.n_s
            elif name == 'alpha_s':
                value = self.pm.alpha_s
            elif name == 'beta_s':
                value = self.pm.beta_s
            elif name == 'r':
                # This is at the pivot scale
                value = self.pm.r
            elif name == 'r_0002':
                # at k_pivot = 0.002/Mpc
                value = self.pm.r*(0.002/self.pm.k_pivot)**(
                    self.pm.n_t-self.pm.n_s-1+0.5*self.pm.alpha_s*np.log(
                        0.002/self.pm.k_pivot))
            elif name == 'n_t':
                value = self.pm.n_t
            elif name == 'alpha_t':
                value = self.pm.alpha_t
            elif name == 'V_0':
                value = self.pm.V0
            elif name == 'V_1':
                value = self.pm.V1
            elif name == 'V_2':
                value = self.pm.V2
            elif name == 'V_3':
                value = self.pm.V3
            elif name == 'V_4':
                value = self.pm.V4
            elif name == 'epsilon_V':
                eps1 = self.pm.r*(1./16.-0.7296/16.*(self.pm.r/8.+self.pm.n_s-1.))
                eps2 = -self.pm.n_s+1.-0.7296*self.pm.alpha_s-self.pm.r*(1./8.+1./8.*(self.pm.n_s-1.)*(-0.7296-1.5))-(self.pm.r/8.)**2*(-0.7296-1.)
                value = eps1*((1.-eps1/3.+eps2/6.)/(1.-eps1/3.))**2
            elif name == 'eta_V':
                eps1 = self.pm.r*(1./16.-0.7296/16.*(self.pm.r/8.+self.pm.n_s-1.))
                eps2 = -self.pm.n_s+1.-0.7296*self.pm.alpha_s-self.pm.r*(1./8.+1./8.*(self.pm.n_s-1.)*(-0.7296-1.5))-(self.pm.r/8.)**2*(-0.7296-1.)
                eps23 = 1./8.*(self.pm.r**2/8.+(self.pm.n_s-1.)*self.pm.r-8.*self.pm.alpha_s)
                value = (2.*eps1-eps2/2.-2./3.*eps1**2+5./6.*eps1*eps2-eps2**2/12.-eps23/6.)/(1.-eps1/3.)
            elif name == 'ksi_V^2':
                eps1 = self.pm.r*(1./16.-0.7296/16.*(self.pm.r/8.+self.pm.n_s-1.))
                eps2 = -self.pm.n_s+1.-0.7296*self.pm.alpha_s-self.pm.r*(1./8.+1./8.*(self.pm.n_s-1.)*(-0.7296-1.5))-(self.pm.r/8.)**2*(-0.7296-1.)
                eps23 = 1./8.*(self.pm.r**2/8.+(self.pm.n_s-1.)*self.pm.r-8.*self.pm.alpha_s)
                value = 2.*(1.-eps1/3.+eps2/6.)*(2.*eps1**2-3./2.*eps1*eps2+eps23/4.)/(1.-eps1/3.)**2
            elif name == 'exp_m_2_tau_As':
                value = np.exp(-2.*self.th.tau_reio)*self.pm.A_s
            elif name == 'phi_min':
                value = self.pm.phi_min
            elif name == 'phi_max':
                value = self.pm.phi_max
            elif name == 'sigma8':
                self.compute(["fourier"])
                if (self.pt.has_pk_matter == False):
                    raise CosmoSevereError("No power spectrum computed. In order to get sigma8, you must add mPk to the list of outputs.")
                value = self.sigma8()
            elif name == 'sigma8_cb':
                self.compute(["fourier"])
                if (self.pt.has_pk_matter == False):
                    raise CosmoSevereError("No power spectrum computed. In order to get sigma8_cb, you must add mPk to the list of outputs.")
                value =  self.sigma8_cb()
            elif name == 'k_eq':
                value = self.ba.a_eq*self.ba.H_eq
            elif name == 'a_eq':
                value = self.ba.a_eq
            elif name == 'z_eq':
                value = 1./self.ba.a_eq-1.
            elif name == 'H_eq':
                value = self.ba.H_eq
            elif name == 'tau_eq':
                value = self.ba.tau_eq
            elif name == 'g_sd':
                self.compute(["distortions"])
                if (self.sd.has_distortions == False):
                    raise CosmoSevereError("No spectral distortions computed. In order to get g_sd, you must add sd to the list of outputs.")
                value = self.sd.sd_parameter_table[0]
            elif name == 'y_sd':
                self.compute(["distortions"])
                if (self.sd.has_distortions == False):
                    raise CosmoSevereError("No spectral distortions computed. In order to get y_sd, you must add sd to the list of outputs.")
                value = self.sd.sd_parameter_table[1]
            elif name == 'mu_sd':
                self.compute(["distortions"])
                if (self.sd.has_distortions == False):
                    raise CosmoSevereError("No spectral distortions computed. In order to get mu_sd, you must add sd to the list of outputs.")
                value = self.sd.sd_parameter_table[2]
            else:
                raise CosmoSevereError("%s was not recognized as a derived parameter" % name)
            derived[name] = value
        return derived

    def get_derived_parameter(self, name):
        """
        Return a single derived parameter value

        Function similar to get_current_derived_parameters(), but taking a single parameter
        name (instead of a list of names) and returning directly its single value. The full
        list of accepted parameters is defined and documented in get_current_derived_parameters()

        Parameters
        ----------
        name : str
            A single name among those accepted by get_current_derived_parameters()

        Returns
        -------
        value : float
            The derived parameter value associated with 'name'
        """

        return self.get_current_derived_parameters([name])[name]

    def nonlinear_scales(self, z, z_size):
        """
        nonlinear_scales(z, z_size)

        Return the nonlinear scale for all the redshift specified in z, of size
        z_size

        Parameters
        ----------
        z : numpy array
            Array of requested redshifts
        z_size : int
            Size of the redshift array

        Returns
        -------
        k_nl : float
            Nonlinear scale inferred from total matter spectrum
        k_cb : float
            Nonlinear scale inferred from CDM+baryon spectrum
        """

        self.compute(["fourier"])

        if self.fo.method == self.fo.nl_none:
            raise CosmoSevereError("To call 'nonlinear_scales' you have to set non_linear to 'halofit' or 'hmcode'.")

        k_nl = np.zeros(z_size,'float64')
        k_nl_cb = np.zeros(z_size,'float64')

        for index_z in range(z_size):
            k_nl[index_z], k_nl_cb[index_z] = self.fo.fourier_k_nl_at_z(z[index_z])

        return k_nl, k_nl_cb

    def nonlinear_scale(self, z, z_size):
        """
        Return the wavenumber associated to the nonlinearity scale for an array of redshifts
        This function is deprecated, use nonlinear_scales() instead

        Return the wavenumber k_nl(z) associated to the nonlinearity
        scale for an array of z_size redshifts. The nonlinearity
        scale is defined and computed within the Halofit or HMcode
        external modules.

        Parameters
        ----------
        z : float array
            Array of requested redshifts
        z_size : int
            Size of the redshift array

        Returns
        -------
        k_nl : float array
            Array of k_nl (z)
        """

        _warn_deprecated('nonlinear_scale is deprecated and will be removed in the future. Instead, call nonlinear_scales(z, z_size)[0].')

        return self.nonlinear_scales(z, z_size)[0]

    # this function is deprecated
    def nonlinear_scale_cb(self, z, z_size):
        """
        Return the wavenumber associated to the nonlinearity scale (computed using the CDM+baryon spectrum) for an array of redshifts

        Return the wavenumber k_nl_cb(z) associated to the
        nonlinearity scale (computed using the CDM+baryon spectrum)
        for an array of z_size redshifts. The nonlinearity scale is
        defined and computed within the Halofit or HMcode external
        modules.

        Parameters
        ----------
        z : float array
            Array of requested redshifts
        z_size : int
            Size of the redshift array

        Returns
        -------
        k_nl_cb  : float array
            Array of k_nl_cb(z)
        """
        self.compute(["fourier"])

        if (self.ba.Omega0_ncdm_tot == 0.):
            raise CosmoSevereError("No massive neutrinos. You must use pk, rather than pk_cb.")

        _warn_deprecated('nonlinear_scale_cb is deprecated and will be removed in the future. Instead, call nonlinear_scales(z, z_size)[1].')

        return self.nonlinear_scales(z, z_size)[1]


    def __call__(self, ctx):
        """
        Function to interface with CosmoHammer

        Parameters
        ----------
        ctx : context
                Contains several dictionaries storing data and cosmological
                information

        """
        data = ctx.get('data')  # recover data from the context

        # If the module has already been called once, clean-up
        if self.state:
            self.struct_cleanup()

        # Set the module to the current values
        self.set(data.cosmo_arguments)
        self.compute(["lensing"])

        # Compute the derived paramter value and store them
        params = ctx.getData()
        self.get_current_derived_parameters(
            data.get_mcmc_parameters(['derived']))
        for elem in data.get_mcmc_parameters(['derived']):
            data.mcmc_parameters[elem]['current'] /= \
                data.mcmc_parameters[elem]['scale']
            params[elem] = data.mcmc_parameters[elem]['current']

        ctx.add('boundary', True)
        # Store itself into the context, to be accessed by the likelihoods
        ctx.add('cosmo', self)

    def get_pk_arrays(self, k, z, k_size, z_size, nonlinear):
        """Fast function to get the power spectrum on a k and z array

        This function returns the linear or nonlinear matter power
        spectra of total matter and CDM+baryon on a grid of k and z
        values, letting the C function fourier_pks_at_kvec_and_zvec do
        the interpolation.

        Parameters
        ----------
        k : float array
            Vector of wavenumber values of size k_size

        z : for array
            Vector of z values of size z_size

        k_size : int
            Size of k vector

        z_size : int
            Size of z vector

        nonlinear : bool
            Whether to return the nonlinear or linear power spectrum

        Returns
        -------
        array_out_pk : float array
            Array of total matter power spectrum P_m(k,z)

        array_out_pk_cb : float array
            Array of CDM+baryon power spectrum P_m(k,z)
        """
        self.compute(["fourier"])
        if nonlinear == 0:
            array_out_pk, array_out_pk_cb = self.fo.fourier_pks_at_kvec_and_zvec(self.fo.pk_linear, k, k_size, z, z_size)
        else:
            array_out_pk, array_out_pk_cb = self.fo.fourier_pks_at_kvec_and_zvec(self.fo.pk_nonlinear, k, k_size, z, z_size)

        return array_out_pk, array_out_pk_cb

    def get_pk_array(self, k, z, k_size, z_size, nonlinear):
        """
        Return the total matter power spectrum P_m(k,z) computed with a fast method on a k and z array.
        This function is deprecated. Use get_pk_arrays instead

        Return the total matter power spectrum P_m(k,z) (in Mpc**3)
        for an array of k values (in 1/Mpc) and z values, computed
        using a faster algorithm that with .get_pk(). The output is a
        flattened array index as pk[index_z*k_size+index_k].

        This function requires that the 'ouput' field contains at
        least 'mPk'.

        If 'non linear' is set to a non-linear method in CLASS, this
        function returns either the linear or non-linear power
        spectrum, depending on the argument 'nonlinear'. If 'non
        linear' is not set in CLASS, the argument 'nonlinear' should
        be set to 'False'.

        Parameters
        ----------
        k : float array
            Wavenumber array (one-dimensional, size k_size)
        z : float array
            Redshift array (one-dimensional, size z_size)
        k_size : int
            Number of k values
        z_size : int
            Number of redshift values
        nonlinear : bool
            Whether to return the nonlinear or linear power spectrum

        Returns
        -------
        pk : float array
            Flattened array of total matter power spectrum indexed as pk[index_z*k_size+index_k]
        """

        _warn_deprecated('get_pk_array is deprecated and will be removed in the future. Instead, call get_pk_arrays(k, z, k_size, z_size, nonlinear))[0].')

        return self.get_pk_arrays(k, z, k_size, z_size, nonlinear)[0]


    # This function is deprecated. Use get_pk_arrays instead
    def get_pk_cb_array(self, k, z, k_size, z_size, nonlinear):
        """
        Return the CDM+baryon power spectrum P_cb(k,z) computed with a fast method on a k and z array

        Return the CDM+baryon power spectrum P_cb(k,z) (in Mpc**3)
        for an array of k values (in 1/Mpc) and z values, computed
        using a faster algorithm that with .get_pk_cb(). The output is a
        flattened array index as pk_cb[index_z*k_size+index_k].

        This function requires that the 'ouput' field contains at
        least 'mPk'.

        If 'non linear' is set to a non-linear method in CLASS, this
        function returns either the linear or non-linear power
        spectrum, depending on the argument 'nonlinear'. If 'non
        linear' is not set in CLASS, the argument 'nonlinear' should
        be set to 'False'.

        Parameters
        ----------
        k : float array
            Wavenumber array (one-dimensional, size k_size)
        z : float array
            Redshift array (one-dimensional, size z_size)
        k_size : int
            Number of k values
        z_size : int
            Number of redshift values
        nonlinear : bool
            Whether to return the nonlinear or linear power spectrum

        Returns
        -------
        pk_cb : float array
            Flattened array of CDM+baryon power spectrum indexed as pk_cb[index_z*k_size+index_k]
        """

        _warn_deprecated('get_pk_cb_array is deprecated and will be removed in the future. Instead, call get_pk_arrays(k, z, k_size, z_size, nonlinear))[1].')

        return self.get_pk_arrays(k, z, k_size, z_size, nonlinear)[1]


    def spectral_distortion_amplitudes(self):
        """
        Return the spectral distortion amplitudes g, mu, y, etc.

        Return the spectral distortion amplitude for each distorsion
        type g, mu, y, and residuals. The number of outputs beyond (g,
        mu, y) is the number of PCA components requested by the user
        using the input parameteer 'sd_PCA_size'

        This function requires that the 'ouput' field contains at least 'Sd'.

        Parameters
        ----------
        None

        Returns
        -------
        sd_type_amps : float array
            Spectral distortion amplitudes
        """
        self.compute(["distortions"])
        if self.sd.type_size == 0:
            raise CosmoSevereError("No spectral distortions have been calculated. Check that the output contains 'Sd' and the compute level is at least 'distortions'.")
        sd_type_amps = np.zeros(self.sd.type_size,'float64')
        sd_type_amps[:] = self.sd.sd_parameter_table[:self.sd.type_size]
        return sd_type_amps

    def spectral_distortion(self):
        """
        Return the shape of the total spectral distortion as a function of frequency

        Return the shape of the total spectral distortion (units of
        10^26 W m^-2 Hz^-1 sr^-1) as a function of frequency (units of
        GHz).

        This function requires that the 'ouput' field contains at least 'Sd'.

        Parameters
        ----------
        None

        Returns
        -------
        sd_nu : float array
            Array of frequencies nu/[1 GHz] (units of GHz)

        sd_amp : float array
            Array of total spectral distortion at these frequencies (units of 10^26 W m^-2 Hz^-1 sr^-1)
        """
        self.compute(["distortions"])
        if self.sd.x_size == 0:
            raise CosmoSevereError("No spectral distortions have been calculated. Check that the output contains 'Sd' and the compute level is at least 'distortions'.")
        sd_amp = np.zeros(self.sd.x_size,'float64')
        sd_nu = np.zeros(self.sd.x_size,'float64')
        sd_amp[:] = self.sd.DI*self.sd.DI_units*1.e26
        sd_nu[:] = self.sd.x*self.sd.x_to_nu
        return sd_nu,sd_amp

    def Omega0_m(self):
        """
        Return the Omega of total matter

        Return the fractional density Omega (dimensionless) of total
        non-relativistic matter (baryons, dark matter, massive
        neutrinos...) evaluated today. Strictly identical to the
        previously defined property Omega_m, but we leave it not to
        break compatibility.

        Parameters
        ----------
        None

        Returns
        -------
        Omega0_m : float
            Omega of total matter
        """
        return self.ba.Omega0_m

    def Omega0_k(self):
        """
        Return the Omega of curvature

        Return the effective fractional density Omega (dimensionless) of curvature evaluated today.
        Strictly identical to the previously defined
        property Omega_k, but we leave it not to break
        compatibility.

        Parameters
        ----------
        None

        Returns
        -------
        Omega0_k : float
            Omega of curvature
        """
        return self.ba.Omega0_k

    def Omega0_cdm(self):
        """
        Return the Omega of cdm

        Return the fractional density Omega (dimensionless) of CDM
        evaluated today. Strictly identical to the previously defined
        property Omega_cdm, but we leave it not to break
        compatibility.

        Parameters
        ----------
        None

        Returns
        -------
        Omega0_cdm : float
            Omega of CDM
        """
        return self.ba.Omega0_cdm

    def get_sources(self):
        """
        Return the source functions stored in the perturbation module at all sampled (k, tau)

        After integrating all perturbations (more precisely, all
        transfer functions) over time, the CLASS perturbation module
        stores a list of the most important combinations of them on a
        grid of (k,tau) values. This includes the combinations used
        later to compute the CMB and LSS observables. This function
        retrieves these source functions directly from the CLASS
        structure 'perturbations', and returns them together with the
        values of k and tau at which they are sampled.

        The output is a dictionary whose keys belong to the list:
        -'p' for the CMB polarization source
        -'phi' for the metric fluctuation phi of the Newtonian gauge
        -'phi_plus_psi' for the metric fluctuation phi+psi of the Newtonian gauge
        -'phi_prime' for the metric fluctuation phi' of the Newtonian gauge
        -'psi' for the metric fluctuation psi of the Newtonian gauge
        -'H_T_Nb_prime' for the metric fluctuation H_T' of the Nboisson gauge
        -'k2gamma_Nb' for the k^2 gamma of the Nboisson gauge
        -'h' for the metric fluctuation h of the synchronouys gauge
        -'h_prime'  for the metric fluctuation h' of the synchronouys gauge
        -'eta' for the metric fluctuation eta of the synchronouys gauge
        -'eta_prime'  for the metric fluctuation eta' of the synchronouys gauge
        -'delta_tot'  for the total density fluctuation
        -'delta_m' for the non-relativistic density fluctuation
        -'delta_cb' for the CDM+baryon density fluctuation
        -'delta_g' for the photon density fluctuation
        -'delta_b' for the baryon density fluctuation
        -'delta_cdm' for the CDM density fluctuation
        -'delta_idm' for the interacting DM density fluctuation
        -'delta_dcdm' for the decaying DM density fluctuation
        -'delta_fld' for the fluid density fluctuation
        -'delta_scf' for the scalar field density fluctuation
        -'delta_dr' for the decay radiation density fluctuation
        -'delta_ur' for the ultra-relativistic density fluctuation
        -'delta_idr' for the interacting dark radiation density fluctuation
        -'delta_ncdm[i]' for the ncdm[i] density fluctuation
        -'theta_tot' for the total velocity divergence
        -'theta_m' for the non-relativistic velocity divergence
        -'theta_cb' for the CDM+baryon velocity divergence
        -'theta_g' for the photon velocity divergence
        -'theta_b' for the baryon velocity divergence
        -'theta_cdm' for the CDM velocity divergence
        -'theta_idm' for the interacting DM velocity divergence
        -'theta_dcdm' for the decaying DM velocity divergence
        -'theta_fld' for the fluid velocity divergence
        -'theta_scf' for the scalar field velocity divergence
        -'theta_dr' for the decayt radiation velocity divergence
        -'theta_ur' for the ultra-relativistic velocity divergence
        -'theta_ncdm[i]' for the ncdm[i] velocity divergence

        The list of actual keys in the returned dictionary depends on
        what the user requested in the 'output' field.

        For each key, the returned dictionary contains an array of sources, indexed as:

        sources['key'][index_k][index_tau]

        Parameters
        ----------
        None

        Returns
        -------
        sources : dict
            Dictionary containing the source functions sources['key'][index_k][index_tau] (dimensionless)
        numpy array : k_array
            Array of k values (units of 1/Mpc)
        numpy array : tau_array
            Array of tau values (units of Mpc)
        """
        self.compute(["fourier"])
        sources = {}


        #int index_k, index_tau, i_index_type;
        #int index_type;
        index_md = self.pt.index_md_scalars
        k = self.pt.k[index_md]
        tau = self.pt.tau_sampling
        index_ic = self.pt.index_ic_ad
        k_size = self.pt.k_size[index_md]
        tau_size = self.pt.tau_size
        tp_size = self.pt.tp_size[index_md]
        sources_ptr = self.pt.sources
        tmparray = np.zeros((k_size, tau_size))
        k_array = np.zeros(k_size)
        tau_array = np.zeros(tau_size)

        names = []

        for index_k in range(k_size):
            k_array[index_k] = k[index_k]
        for index_tau in range(tau_size):
            tau_array[index_tau] = tau[index_tau]

        indices = []

        if self.pt.has_source_t:
            indices.extend([
                self.pt.index_tp_t0,
                self.pt.index_tp_t1,
                self.pt.index_tp_t2
                ])
            names.extend([
                "t0",
                "t1",
                "t2"
                ])
        if self.pt.has_source_p:
            indices.append(self.pt.index_tp_p)
            names.append("p")
        if self.pt.has_source_phi:
            indices.append(self.pt.index_tp_phi)
            names.append("phi")
        if self.pt.has_source_phi_plus_psi:
            indices.append(self.pt.index_tp_phi_plus_psi)
            names.append("phi_plus_psi")
        if self.pt.has_source_phi_prime:
            indices.append(self.pt.index_tp_phi_prime)
            names.append("phi_prime")
        if self.pt.has_source_psi:
            indices.append(self.pt.index_tp_psi)
            names.append("psi")
        if self.pt.has_source_H_T_Nb_prime:
            indices.append(self.pt.index_tp_H_T_Nb_prime)
            names.append("H_T_Nb_prime")
        if self.pt.index_tp_k2gamma_Nb:
            indices.append(self.pt.index_tp_k2gamma_Nb)
            names.append("k2gamma_Nb")
        if self.pt.has_source_h:
            indices.append(self.pt.index_tp_h)
            names.append("h")
        if self.pt.has_source_h_prime:
            indices.append(self.pt.index_tp_h_prime)
            names.append("h_prime")
        if self.pt.has_source_eta:
            indices.append(self.pt.index_tp_eta)
            names.append("eta")
        if self.pt.has_source_eta_prime:
            indices.append(self.pt.index_tp_eta_prime)
            names.append("eta_prime")
        if self.pt.has_source_delta_tot:
            indices.append(self.pt.index_tp_delta_tot)
            names.append("delta_tot")
        if self.pt.has_source_delta_m:
            indices.append(self.pt.index_tp_delta_m)
            names.append("delta_m")
        if self.pt.has_source_delta_cb:
            indices.append(self.pt.index_tp_delta_cb)
            names.append("delta_cb")
        if self.pt.has_source_delta_g:
            indices.append(self.pt.index_tp_delta_g)
            names.append("delta_g")
        if self.pt.has_source_delta_b:
            indices.append(self.pt.index_tp_delta_b)
            names.append("delta_b")
        if self.pt.has_source_delta_cdm:
            indices.append(self.pt.index_tp_delta_cdm)
            names.append("delta_cdm")
        if self.pt.has_source_delta_idm:
            indices.append(self.pt.index_tp_delta_idm)
            names.append("delta_idm")
        if self.pt.has_source_delta_dcdm:
            indices.append(self.pt.index_tp_delta_dcdm)
            names.append("delta_dcdm")
        if self.pt.has_source_delta_fld:
            indices.append(self.pt.index_tp_delta_fld)
            names.append("delta_fld")
        if self.pt.has_source_delta_scf:
            indices.append(self.pt.index_tp_delta_scf)
            names.append("delta_scf")
        if self.pt.has_source_delta_dr:
            indices.append(self.pt.index_tp_delta_dr)
            names.append("delta_dr")
        if self.pt.has_source_delta_ur:
            indices.append(self.pt.index_tp_delta_ur)
            names.append("delta_ur")
        if self.pt.has_source_delta_idr:
            indices.append(self.pt.index_tp_delta_idr)
            names.append("delta_idr")
        if self.pt.has_source_delta_ncdm:
            for incdm in range(self.ba.N_ncdm):
              indices.append(self.pt.index_tp_delta_ncdm1+incdm)
              names.append("delta_ncdm[{}]".format(incdm))
        if self.pt.has_source_theta_tot:
            indices.append(self.pt.index_tp_theta_tot)
            names.append("theta_tot")
        if self.pt.has_source_theta_m:
            indices.append(self.pt.index_tp_theta_m)
            names.append("theta_m")
        if self.pt.has_source_theta_cb:
            indices.append(self.pt.index_tp_theta_cb)
            names.append("theta_cb")
        if self.pt.has_source_theta_g:
            indices.append(self.pt.index_tp_theta_g)
            names.append("theta_g")
        if self.pt.has_source_theta_b:
            indices.append(self.pt.index_tp_theta_b)
            names.append("theta_b")
        if self.pt.has_source_theta_cdm:
            indices.append(self.pt.index_tp_theta_cdm)
            names.append("theta_cdm")
        if self.pt.has_source_theta_idm:
            indices.append(self.pt.index_tp_theta_idm)
            names.append("theta_idm")
        if self.pt.has_source_theta_dcdm:
            indices.append(self.pt.index_tp_theta_dcdm)
            names.append("theta_dcdm")
        if self.pt.has_source_theta_fld:
            indices.append(self.pt.index_tp_theta_fld)
            names.append("theta_fld")
        if self.pt.has_source_theta_scf:
            indices.append(self.pt.index_tp_theta_scf)
            names.append("theta_scf")
        if self.pt.has_source_theta_dr:
            indices.append(self.pt.index_tp_theta_dr)
            names.append("theta_dr")
        if self.pt.has_source_theta_ur:
            indices.append(self.pt.index_tp_theta_ur)
            names.append("theta_ur")
        if self.pt.has_source_theta_idr:
            indices.append(self.pt.index_tp_theta_idr)
            names.append("theta_idr")
        if self.pt.has_source_theta_ncdm:
            for incdm in range(self.ba.N_ncdm):
              indices.append(self.pt.index_tp_theta_ncdm1+incdm)
              names.append("theta_ncdm[{}]".format(incdm))

        for index_type, name in zip(indices, names):
            tmparray = np.empty((k_size,tau_size))
            for index_k in range(k_size):
                for index_tau in range(tau_size):
                    tmparray[index_k][index_tau] = sources_ptr[index_md][index_ic*tp_size+index_type][index_tau*k_size + index_k]

            sources[name] = np.asarray(tmparray)

        return (sources, np.asarray(k_array), np.asarray(tau_array))

    def set_baseline(self, baseline_name):
        """
        Set all input parameters to predefined baseline settings

        This function offers an opportunity to quickly set all input parameters in one single line.

        Currently, the possible predefined setting names are:

        1. 'p18lb', or alternatively, any name containing 'planck', '18', 'lens', and 'bao'
           Sets all parameters for computing the lensed and unlensed CMB l's and the matter power spectrum P(k) at z=0
           (linear and non-linear with Halofit corrections)
           for the best-fit model of the case 'Planck TTTEEE+lens + BAO' of the Planck 2018 papers.

        2. 'p18l', or alternatively, any name containing 'planck', '18', and 'lens'
           Sets all parameters for computing the lensed and unlensed CMB l's and the matter power spectrum P(k) at z=0
           (linear and non-linear with Halofit corrections)
           for the best-fit model of the case 'Planck TTTEEE+lens' of the Planck 2018 papers.

        3. 'p18', or alternatively, any name containing 'planck' and '18'
           Sets all parameters for computing the lensed and unlensed CMB l's and the matter power spectrum P(k) at z=0
           (linear and non-linear with Halofit corrections)
           for the best-fit model of the case 'Planck TTTEEE' of the Planck 2018 papers.

        This choice of parameter settings is the same as in the baseline input files (input/baseline*.param)
        of montepython [https://github.com/brinckmann/montepython_public] (see also 1210.7183, 1804.07261)

        Parameters
        ----------
        baseline_name : str
            Predefined setting name

        Returns
        -------
        None
        """
        # Taken from montepython [https://github.com/brinckmann/montepython_public] (see also 1210.7183, 1804.07261)
        if ('planck' in baseline_name and '18' in baseline_name and 'lens' in baseline_name and 'bao' in baseline_name) or 'p18lb' in baseline_name.lower():
          self.set({'omega_b':2.255065e-02,
                    'omega_cdm':1.193524e-01,
                    'H0':6.776953e+01,
                    'A_s':2.123257e-09,
                    'n_s':9.686025e-01,
                    'z_reio':8.227371e+00,

                    'N_ur':2.0328,
                    'N_ncdm':1,
                    'm_ncdm':0.06,
                    'T_ncdm':0.71611,

                    'output':'mPk, tCl, pCl, lCl',
                    'lensing':'yes',
                    'P_k_max_h/Mpc':1.0,
                    'non_linear':'halofit'
                    })

        elif ('planck' in baseline_name and '18' in baseline_name and 'lens' in baseline_name) or 'p18l' in baseline_name.lower():
          self.set({'omega_b':2.236219e-02,
                    'omega_cdm':1.201668e-01,
                    'H0':6.726996e+01,
                    'A_s':2.102880e-09,
                    'n_s':9.661489e-01,
                    'z_reio':7.743057e+00,

                    'N_ur':2.0328,
                    'N_ncdm':1,
                    'm_ncdm':0.06,
                    'T_ncdm':0.71611,

                    'output':'mPk, tCl, pCl, lCl',
                    'lensing':'yes',
                    'P_k_max_h/Mpc':1.0,
                    'non_linear':'halofit'
                    })

        elif ('planck' in baseline_name and '18' in baseline_name) or 'p18' in baseline_name.lower():
          self.set({'omega_b':2.237064e-02,
                    'omega_cdm':1.214344e-01,
                    'H0':6.685836e+01,
                    'A_s':2.112203e-09,
                    'n_s':9.622800e-01,
                    'z_reio':7.795700e+00,

                    'N_ur':2.0328,
                    'N_ncdm':1,
                    'm_ncdm':0.06,
                    'T_ncdm':0.71611,

                    'output':'mPk, tCl, pCl, lCl',
                    'lensing':'yes',
                    'P_k_max_h/Mpc':1.0})
        else:
          raise CosmoSevereError("Unrecognized baseline case '{}'".format(baseline_name))
