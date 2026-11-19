import numpy as np
from scipy.integrate import quad
from scipy.optimize import root_scalar
from .constants import *
from .accretion import AccretionSeries, Qfit
from .references import MODEL_REFERENCES, export_references as _export_references


# ===================================================================
class BinaryAlphaDisk:
    """Helper class for generating periodic flux curves from accretion onto eccentric (equal-mass for now) binaries

    Parameters
    ----------
    eccentricity: 
        desired binary eccentricity for accretion series (max 0.8)
    period_yr:
        binary's orbital period in years 
    total_mass_msun:
        total binary mass in solar-masses
    luminosity_distance_pc:
        luminosity distance to the source binary in parsec
    eddington_ratio (optional, default=1.0):
        ratio of the total rate onto the binary to the eddington rate
    accretion_efficiency (optional, default=0.1):
        efficiency at which gravitational energy is converted to radiation
    md_inner_edge_risco (optional, default=1.0):
        inner edge of each minidisk in units of its isco-radius
        for integrating the minidisk spectrum
    cbd_inner_edge_a (optional, default=2.0):
        inner edge of the circumbinary disk in units of the binary semi-major axis distance
        for integrating the outer-disk spectrum
    cbd_outer_edge_a (optional, default=100.0):
        outer edge of the circumbinary disk in units of the binary semi-major axis distance
        for integrating the outer-disk spectrum
    inclination_deg (optional, default=0.0):
        viewing inclination for the coplanar binary-disk system in degrees
        0 degrees is face on; 90 degrees is edge on
    barycenter_velocity_c (optional, default=0.0):
        line-of-sight velocity of the system barycenter in units of c (speed of light)
        setting >= 1 may cause problems
    argument_of_pericenter_deg (optional, default=0.0):
        argument of pericenter for eccentric binary orbit (see D'Orazio, Duffell & Tiede 2024)
    spectral_slope_lnln (optional, default=-1.0):
        dlog(Fnu)/dlog(nu) of the emitting spectrum in the observing band for boosting
    geometric_dimming (optional, default=False):
        include dimming due to the geometrical projection associated with inclination i
        set to True for standard blackbody disk
    retrograde (optional, default=False):
        flag for a retrograde configuration
    mass_ratio (optional, default=1.0):
        secondary-to-primary mass ratio q (0 < q <= 1) [currently does nothing -- placeholder for coming updates]

    Public methods
    --------------
    fnu_primary   : specific flux from the primary's minidisk at a given frequency
    fnu_secondary : specific flux from the secondary's minidisk at a given frequency
    fnu_cbd       : specific flux from the outer-disk at a given frequency
    fnu_total     : specific flux of the full system at a given frequency
    primary_flux_ratio   : specific flux ratio of the primary's minidisk component to the total
    secondary_flux_ratio : specific flux ratio of the secondary's minidisk component to the total
    disk_flux_ratio      : specific flux ratio of the outer-disk component to the total
    lensing_boosting_magnification : magnification factor from line of sight Doppler + lensing effects
    references : gives a tuple of reference keys associated to BibTex entries in citations.bib

    """
    def __init__(self, 
                 eccentricity:float,
                 period_yr:float, 
                 total_mass_msun:float, 
                 luminosity_distance_pc:float,
                 eddington_ratio:float=1.0, 
                 accretion_efficiency:float=0.1,
                 md_inner_edge_risco:float=1.0,
                 cbd_inner_edge_a:float=2.0,
                 cbd_outer_edge_a:float=100.0,
                 inclination_deg:float=0.0,  
                 barycenter_velocity_c:float=0.0, 
                 argument_of_pericenter_deg:float=0.0,
                 spectral_slope_lnln:float=-1.0,
                 geometric_dimming:bool=False,
                 retrograde:bool=False,
                 mass_ratio:float=1.0, # 0 < q < 1; be careful when using with acc. variability because changes iscos/inner boundary temps
                 ):
        self.q = mass_ratio
        self.p = period_yr * yr2sec
        self.m = total_mass_msun * Msun_cgs
        self.i = inclination_deg * (np.pi / 180.) # NOTE: consistent for boosting
        self.a = _semi_major_axis(self.p, self.m)
        self.ecc = eccentricity
        self.mdot = eddington_ratio * _eddington_accretion_rate(self.m, accretion_efficiency)
        self.qfac = Qfit(eccentricity, retro=retrograde)
        self.dlum = luminosity_distance_pc * pc2cm
        self.m1  = self.m  / (1.0 + self.q)
        self.m2  = self.m1 * self.q
        self.dm1 = self.mdot / (1.0 + self.qfac)
        self.dm2 = self.qfac * self.dm1
        self.rin_md1  = md_inner_edge_risco * _risco(self.m1)
        self.rin_md2  = md_inner_edge_risco * _risco(self.m2)
        self.rout_md1 = 0.27 * self.q**(-0.3) * self.a
        self.rout_md2 = 0.27 * self.q**(+0.3) * self.a
        self.rin_cbd  = cbd_inner_edge_a * self.a
        self.rout_cbd = cbd_outer_edge_a * self.a
        self.temp1 = _disk_temperature_r(self.m1, self.dm1 , self.rin_md1)
        self.temp2 = _disk_temperature_r(self.m2, self.dm2 , self.rin_md2)
        self.temp3 = _disk_temperature_r(self.m , self.mdot, self.rin_cbd)
        self.vbary = barycenter_velocity_c * c_cgs
        self.pomega = argument_of_pericenter_deg * (np.pi / 180.)
        self.alphanu = spectral_slope_lnln
        self.geometry = np.cos(self.i) if geometric_dimming else 1.0

    # -------------------------------------------------------------------------
    def fnu_primary(self, nu):
        """specific flux from the primary's minidisk at a given frequency

        nu : observing frequency in Hz
        """
        return _fnu_disk(nu, self.temp1, self.rin_md1, self.rout_md1, self.geometry, self.dlum)

    def fnu_secondary(self, nu):
        """specific flux from the secondary's minidisk at a given frequency

        nu : observing frequency in Hz
        """
        return _fnu_disk(nu, self.temp2, self.rin_md2, self.rout_md2, self.geometry, self.dlum)

    def fnu_cbd(self, nu):
        """specific flux from the outer-disk at a given frequency

        nu : observing frequency in Hz
        """
        return _fnu_disk(nu, self.temp3, self.rin_cbd, self.rout_cbd, self.geometry, self.dlum)

    def fnu_total(self, nu):
        """specific flux of the full system at a given frequency

        nu : observing frequency in Hz
        """
        return self.fnu_primary(nu) + self.fnu_secondary(nu) + self.fnu_cbd(nu)

    def primary_flux_ratio(self, nu):
        """specific flux ratio of the primary's minidisk component to the total

        nu : observing frequency in Hz
        """
        return self.fnu_primary(nu) / self.fnu_total(nu)

    def secondary_flux_ratio(self, nu):
        """specific flux ratio of the secondary's minidisk component to the total

        nu : observing frequency in Hz
        """
        return self.fnu_secondary(nu) / self.fnu_total(nu)

    def disk_flux_ratio(self, nu):
        """specific flux ratio of the outer-disk component to the total

        nu : observing frequency in Hz
        """
        return 1.0 - self.primary_flux_ratio(nu) - self.secondary_flux_ratio(nu)

    # -------------------------------------------------------------------------
    def lensing_boosting_magnification(self, time, fs, lensing=True, boosting=True):
        """calculate magnification factor from lensing+boosting effects

        time : array of times in units of orbits (typically from an AccretionSeries object)
        fs   : fraction of total light coming from the secondary
                := 0 when all from primary
                := 1 when all from secondary
        lensing : include gravitational lensing magnification
        boosting : include Doppler boosting magnification
        """
        n  = 2 * np.pi / self.p
        a  = (G_cgs * self.m / n**2)**(1./3.)
        m1 = self.m1
        m2 = self.m2
        a1 = a * m2 / self.m
        a2 = a * m1 / self.m
        sini = np.sin(self.i)
        cosi = np.cos(self.i)
        k1 = (n * a1 * sini) / (np.sqrt(1. - self.ecc**2))
        k2 = (n * a2 * sini) / (np.sqrt(1. - self.ecc**2))
        omega = np.pi / 2.
        mean_anomalies = 2 * np.pi * time
        ecc_anomalies  = np.array([_eccentric_anomaly(m, self.ecc) for m in mean_anomalies])
        arg = np.sqrt((1. + self.ecc) / (1. - self.ecc)) * np.tan(ecc_anomalies / 2.)
        true_anomalies = 2. * np.arctan(arg)
        fkep  = 1. - (self.ecc * np.cos(ecc_anomalies))
        floor = 1e-10
        r  = a  * fkep
        r1 = a1 * fkep
        r2 = a2 * fkep
        vr1 = self.vbary + k1 * (np.cos(self.pomega + true_anomalies) + self.ecc * np.cos(self.pomega))
        vr2 = self.vbary - k2 * (np.cos(self.pomega + true_anomalies) + self.ecc * np.cos(self.pomega))
        v1_sqr = np.minimum((m2 / self.m)**2 * G_cgs * self.m * (2. / r - 1. / a) / c_cgs**2, 1. - floor)
        v2_sqr = np.minimum((m1 / self.m)**2 * G_cgs * self.m * (2. / r - 1. / a) / c_cgs**2, 1. - floor)
        gam1 = 1. /  np.sqrt(1. - v1_sqr)
        gam2 = 1. /  np.sqrt(1. - v2_sqr)
        dop1 = 1. / (gam1 * (1. - vr1 / c_cgs))**(3. - self.alphanu) if boosting else np.ones(time.shape)
        dop2 = 1. / (gam2 * (1. - vr2 / c_cgs))**(3. - self.alphanu) if boosting else np.ones(time.shape)
        x1 = r1 * (np.cos(omega) * np.cos(self.pomega + true_anomalies) - np.sin(omega) * np.sin(self.pomega + true_anomalies) * cosi)
        y1 = r1 * (np.sin(omega) * np.cos(self.pomega + true_anomalies) + np.cos(omega) * np.sin(self.pomega + true_anomalies) * cosi)
        z1 = r1 * (np.sin(self.pomega + true_anomalies) * sini)
        x2 = -1 * x1 * (m1 / m2)
        y2 = -1 * y1 * (m1 / m2)
        z2 = -1 * z1 * (m1 / m2)
        ml = np.full(z1.shape, m1)
        dl = -z1
        ds = -z2
        flip = (z1 < 0)
        ml[flip] =  m2
        dl[flip] = -z2[flip]
        ds[flip] = -z1[flip]
        dl = ds - dl
        dr = np.sqrt((x1 - x2)**2 + (y1 - y2)**2)
        re = np.sqrt(4 * G_cgs * ml * dl / c_cgs**2)
        u  = dr / (re + 1e-14)
        mlens = (u**2 + 2.) / (u * np.sqrt(u**2 + 4.)) if lensing else np.ones(time.shape)
        magnification = (1 - fs) * dop1 + fs * dop2 * mlens
        magnification[flip] = (1 - fs) * dop1[flip] * mlens[flip] + fs * dop2[flip]
        return magnification

    # -------------------------------------------------------------------------
    @property
    def references(self):
        """Citation keys for the publications associated with the flux model"""
        return MODEL_REFERENCES['BinaryAlphaDisk']


# Internal methods
# -------------------------------------------------------------------------
def _eccentric_anomaly(mean_anomaly, e=1.0):
    m = mean_anomaly
    f = lambda E: E - e * np.sin(E) - m
    E = root_scalar(f, x0=m, x1=m + 0.1, method='secant').root
    return E

def _eddington_luminosity(m):
    LEddMsun = 4. * np.pi * G_cgs * Msun_cgs * mp_cgs * c_cgs / sigT_cgs
    return LEddMsun * (m / Msun_cgs)

def _eddington_accretion_rate(m, eta):
    return _eddington_luminosity(m) / (eta * c_cgs * c_cgs)  

def _risco(m):
    return 6.0 * G_cgs * m / c_cgs**2

def _semi_major_axis(p, m):
    return (p / (2. * np.pi))**(2./3.) * (G_cgs * m)**(1./3.)

def _disk_temperature_r(m, dm, r):
    return (3. * G_cgs * m * dm / (8. * np.pi * r**3 * sigSB_cgs))**(1/4)

def _bnu(nu, r, temp_in, r_in):
    exarg = hp_cgs * nu / (kb_cgs * temp_in * (r/r_in)**(-3./4.))
    if exarg > 700.:
        return 0.0
    return 2. * hp_cgs * nu**3 / c_cgs**2 / np.expm1(exarg)

def _bnu_disk(r, nueval, temp_in, r_in):
    return r * _bnu(nueval, r, temp_in, r_in)

def _fnu_disk(nu, temp_in, r_in, r_out, cosi, dst):
    prefac = 2.0 * np.pi * cosi / dst**2
    return prefac * quad(_bnu_disk, r_in, r_out, args=(nu, temp_in, r_in))[0]


# User callable functions: public API
# =============================================================================
def time(accretion_series:AccretionSeries, period_yr:float):
    """Generate time array for an associated periodic flux series

    Parameters
    ----------
    accretion_series:
        an AccretionSeries object (see accretion.py) for binary of supplied eccentricity
        holds desired number of orbits
    period_yr:
        binary's orbital period in years 

    Return
    ------
    (ndarray) array of observational time in years with same shape as accretion_series.primary/secondary/total
    """
    norb = accretion_series.orbits
    yrs  = norb * period_yr
    nx   = len(accretion_series.primary)
    return np.linspace(0., yrs, nx)

def normalized_flux_series(frequency:float, 
                           accretion_series:AccretionSeries, 
                           period_yr:float, 
                           total_mass_msun:float, 
                           luminosity_distance_pc:float,  
                           eddington_ratio:float=1.0, 
                           accretion_efficiency:float=0.1,
                           md_inner_edge_risco:float=1.0,
                           cbd_inner_edge_a:float=2.0,
                           cbd_outer_edge_a:float=100.0,
                           inclination_deg:float=0.0,
                           barycenter_velocity_c:float=0.0, 
                           argument_of_pericenter_deg:float=0.0,
                           spectral_slope_lnln:float=-1.0,
                           geometric_dimming:bool=False,
                           boosting=False,
                           lensing=False,
                           mass_ratio:float=1.0,
                          ):
    """Generate a periodic flux timeseries at given frequency normalized to the total averaged (in the rest frame) flux

    Parameters
    ----------
    frequency: 
        observation frequency in Hz
    accretion_series:
        an AccretionSeries object (see accretion.py) for binary of supplied eccentricity
        also holds desired number of orbits and fourier modes in the periodic reconstruction
    period_yr:
        binary's orbital period in years 
    total_mass_msun:
        total binary mass in solar-masses
    luminosity_distance_pc:
        luminosity distance to the source binary in parsec
    eddington_ratio (optional, default=1.0):
        ratio of the total rate onto the binary to the eddington rate
    accretion_efficiency (optional, default=0.1):
        efficiency at which gravitational energy is converted to radiation
    md_inner_edge_risco (optional, default=1.0):
        inner edge of each minidisk in units of its isco-radius
        for integrating the minidisk spectrum
    cbd_inner_edge_a (optional, default=2.0):
        inner edge of the circumbinary disk in units of the binary semi-major axis distance
        for integrating the outer-disk spectrum
    cbd_outer_edge_a (optional, default=100.0):
        outer edge of the circumbinary disk in units of the binary semi-major axis distance
        for integrating the outer-disk spectrum
    inclination_deg (optional, default=0.0):
        viewing inclination for the coplanar binary-disk system in degrees
        0 degrees is face on; 90 degrees is edge on
    barycenter_velocity_c (optional, default=0.0):
        line-of-sight velocity of the system barycenter in units of c (speed of light)
        setting >= 1 may cause problems
    argument_of_pericenter_deg (optional, default=0.0):
        argument of pericenter for eccentric binary orbit (see D'Orazio, Duffell & Tiede 2024)
    spectral_slope_lnln (optional, default=-1.0):
        dlog(Fnu)/dlog(nu) of the emitting spectrum in the observing band for boosting
    geometric_dimming (optional, default=False):
        include dimming due to the geometrical projection associated with inclination i
        set to True for standard blackbody disk
    boosting (optional, default=False):
        flag to include Doppler boosting magnifications
    lensing (optional, default=False):
        flag to include lensing magnifications
    mass_ratio (optional, default=1.0):
        secondary-to-primary mass ratio q (0 < q <= 1); accretion variability is currently calibrated for q=1

    Return
    ------
    (ndarray) dimensionless normalized periodic flux timeseries with same shape as accretion_series.primary/secondary/total
    """
    acc = accretion_series
    bad = BinaryAlphaDisk(acc.ecc, 
                          period_yr, 
                          total_mass_msun, 
                          luminosity_distance_pc, 
                          eddington_ratio, 
                          accretion_efficiency, 
                          md_inner_edge_risco, 
                          cbd_inner_edge_a, 
                          cbd_outer_edge_a, 
                          inclination_deg,
                          barycenter_velocity_c, 
                          argument_of_pericenter_deg,
                          spectral_slope_lnln,
                          geometric_dimming,
                          acc.is_retro,
                          mass_ratio=mass_ratio,
                        )
    return normalized_flux_series_from_bad(frequency, acc, bad, boosting=boosting, lensing=lensing)

def periodic_flux_series(frequency:float, 
                         accretion_series:AccretionSeries, 
                         period_yr:float, 
                         total_mass_msun:float, 
                         luminosity_distance_pc:float,
                         eddington_ratio:float=1.0, 
                         accretion_efficiency:float=0.1,
                         md_inner_edge_risco:float=1.0,
                         cbd_inner_edge_a:float=2.0,
                         cbd_outer_edge_a:float=100.0,
                         inclination_deg:float=0.0,
                         barycenter_velocity_c:float=0.0, 
                         argument_of_pericenter_deg:float=0.0,
                         spectral_slope_lnln:float=-1.0,
                         geometric_dimming:bool=False,
                         boosting=False,
                         lensing=False,
                         mass_ratio:float=1.0,
                        ):
    """Generate a periodic flux timeseries at given frequency

    Parameters
    ----------
    frequency: 
        observation frequency in Hz
    accretion_series:
        an AccretionSeries object (see accretion.py) for binary of supplied eccentricity 
        also holds desired number of orbits and fourier modes in the periodic reconstruction
    period_yr:
        binary's orbital period in years 
    total_mass_msun:
        total binary mass in solar-masses
    luminosity_distance_pc:
        luminosity distance to the source binary in parsec
    eddington_ratio (optional, default=1.0):
        ratio of the total rate onto the binary to the eddington rate
    accretion_efficiency (optional, default=0.1):
        efficiency at which gravitational energy is converted to radiation
    md_inner_edge_risco (optional, default=1.0):
        inner edge of each minidisk in units of its isco-radius
        for integrating the minidisk spectrum
    cbd_inner_edge_a (optional, default=2.0):
        inner edge of the circumbinary disk in units of the binary semi-major axis distance
        for integrating the outer-disk spectrum
    cbd_outer_edge_a (optional, default=100.0):
        outer edge of the circumbinary disk in units of the binary semi-major axis distance
        for integrating the outer-disk spectrum
    inclination_deg (optional, default=0.0):
        viewing inclination for the coplanar binary-disk system in degrees
        0 degrees is face on; 90 degrees is edge on
    barycenter_velocity_c (optional, default=0.0):
        line-of-sight velocity of the system barycenter in units of c (speed of light)
        setting >= 1 may cause problems
    argument_of_pericenter_deg (optional, default=0.0):
        argument of pericenter for eccentric binary orbit (see D'Orazio, Duffell & Tiede 2024)
    spectral_slope_lnln (optional, default=-1.0):
        dlog(Fnu)/dlog(nu) of the emitting spectrum in the observing band for boosting
    geometric_dimming (optional, default=False):
        include dimming due to the geometrical projection associated with inclination i
        set to True for standard blackbody disk
    boosting (optional, default=False):
        flag to include Doppler boosting magnifications
    lensing (optional, default=False):
        flag to include lensing magnifications
    mass_ratio (optional, default=1.0):
        secondary-to-primary mass ratio q (0 < q <= 1); accretion variability is currently calibrated for q=1

    Return
    ------
    (ndarray) periodic flux timeseries with same shape as accretion_series.primary/secondary/total in cgs
    """
    acc = accretion_series
    bad = BinaryAlphaDisk(acc.ecc, 
                          period_yr, 
                          total_mass_msun, 
                          luminosity_distance_pc, 
                          eddington_ratio, 
                          accretion_efficiency, 
                          md_inner_edge_risco, 
                          cbd_inner_edge_a, 
                          cbd_outer_edge_a, 
                          inclination_deg,
                          barycenter_velocity_c, 
                          argument_of_pericenter_deg,
                          spectral_slope_lnln,
                          geometric_dimming,
                          acc.is_retro,
                          mass_ratio=mass_ratio,
                        )
    return bad.fnu_total(frequency) * normalized_flux_series_from_bad(frequency, acc, bad, boosting=boosting, lensing=lensing)

# -----------------------------------------------------------------------------
def time_from_bad(accretion_series:AccretionSeries, bad:BinaryAlphaDisk):
    """Generate time array for an associated periodic flux series from a pre-generated BinaryAlphaDisk object

    Parameters
    ----------
    accretion_series:
        an AccretionSeries object (see accretion.py) for binary of supplied eccentricity
        holds desired number of orbits
    bad:
        a BinaryAlphaDisk object containing desired system specifics

    Return
    ------
    (ndarray) array of observational time in years with same shape as accretion_series.primary/secondary/total
    """
    return time(accretion_series, bad.p / yr2sec)

def normalized_flux_series_from_bad(frequency:float, accretion_series:AccretionSeries, bad:BinaryAlphaDisk, boosting=False, lensing=False):
    """Generate a normalized periodic flux timeseries at given frequency from a BinaryAlphaDisk object

    Parameters
    ----------
    frequency: 
        observation frequency in Hz
    accretion_series:
        an AccretionSeries object (see accretion.py) for binary of supplied eccentricity
        holds desired number of orbits
    bad:
        a BinaryAlphaDisk object containing desired system specifics
    boosting (optional, default=False):
        flag to include Doppler boosting magnifications
    lensing (optional, default=False):
        flag to include lensing magnifications

    Return
    ------
    (ndarray) dimensionless normalized periodic flux timeseries with same shape as accretion_series.primary/secondary/total
    """
    acc  = accretion_series
    chi1 = bad.primary_flux_ratio(frequency)
    chi2 = bad.secondary_flux_ratio(frequency)
    mag1 = bad.lensing_boosting_magnification(acc.time, fs=0, boosting=boosting, lensing=lensing) if (boosting or lensing) else 1.0
    mag2 = bad.lensing_boosting_magnification(acc.time, fs=1, boosting=boosting, lensing=lensing) if (boosting or lensing) else 1.0
    disk_flux = 1.0 - chi1 - chi2
    dm1 = acc.primary
    dm2 = acc.secondary
    return chi1 * dm1 / np.mean(dm1) * mag1 + chi2 * dm2 / np.mean(dm2) * mag2 + disk_flux

def periodic_flux_series_from_bad(frequency:float, accretion_series:AccretionSeries, bad:BinaryAlphaDisk, boosting=False, lensing=False):
    """Generate a periodic flux timeseries at given frequency from a BinaryAlphaDisk object

    Parameters
    ----------
    frequency: 
        observation frequency in Hz
    accretion_series:
        an AccretionSeries object (see accretion.py) for binary of supplied eccentricity
        holds desired number of orbits
    bad:
        a BinaryAlphaDisk object containing desired system specifics
    boosting (optional, default=False):
        flag to include Doppler boosting magnifications
    lensing (optional, default=False):
        flag to include lensing magnifications

    Return
    ------
    (ndarray) periodic flux timeseries with same shape as accretion_series.primary/secondary/total in cgs
    """
    return bad.fnu_total(frequency) * normalized_flux_series_from_bad(frequency, accretion_series, bad, boosting=boosting, lensing=lensing)

# -----------------------------------------------------------------------------
def magnitude_from_flux(specific_flux, zero_point_flux):
    """Apparent magnitude in an observing band given any specific flux F_nu and the zero-point (normalizing) flux in that band

    Parameters
    ----------
    specific_flux: 
        an array of specific flux timeseries (e.g. generated from periodic_flux_series)
    zero_point_flux:
        the zero-point normalizing flux for the observing band associated with the frequency of specific_flux

    Return
    ------
    (ndarray) periodic apparent magnitude timeseries with same shape as accretion_series.primary/secondary/total in cgs
    """
    return -2.5 * np.log10(specific_flux / zero_point_flux)

# -----------------------------------------------------------------------------
def export_references(filename, bad, acc=None):
    """Export BibTeX references associated with a BinaryAlphaDisk (and optional AccretionSeries)"""
    if acc is None:
        return _export_references(filename, bad)
    return _export_references(filename, acc, bad)


# To test script by running the module as a script: python -m binlite.flux
#  - requires extra matplotlib dependency
# =============================================================================
if __name__ == '__main__':
    p_yr = 1.0
    m_msun = 2 * 1e9
    fedd = 0.1
    dl_pc = 1.5 * 1e9
    import matplotlib.pyplot as plt
    for x in np.arange(0.2, 1.0, 0.2):
        print('ecc : {:.2f}'.format(x))
        fig, [ax1, ax2] = plt.subplots(2, 1, sharex=True, figsize=[8, 6])
        plt.subplots_adjust(hspace=0.05)
        acc = AccretionSeries(x, n_modes=29, n_orbits=3, retrograde=False)
        bad = BinaryAlphaDisk(x, p_yr, m_msun, dl_pc, eddington_ratio=fedd, retrograde=acc.is_retro)
        yrs = time_from_bad(acc, bad)
        flux = periodic_flux_series_from_bad(vband_nu, acc, bad)
        ax1.plot(yrs, flux, 'C0-')
        ax2.plot(yrs, magnitude_from_flux(flux, vband_fnu0), 'k--')
        ax2.set_xlim([0.0, yrs[-1]])
        ax2.set_ylim([15.8, 14.2])
        ax1.set_ylabel(r'$F_v$')
        ax2.set_ylabel(r'$m_v$')
        ax2.set_xlabel('years')
        ax1.set_title(r'e = {:.2f}'.format(acc.ecc))
        plt.show()
        plt.close()

    # e = 0.7
    # f = vband_nu
    # acc = AccretionSeries(e, n_modes=29, n_orbits=3, retrograde=False)
    # bad = BinaryAlphaDisk(e, p_yr, m_msun, dl_pc, eddington_ratio=fedd, retrograde=acc.is_retro)
    # yrs = time_from_bad(acc, bad)
    # flux_tot = normalized_flux_series_from_bad(f, acc, bad)
    # chi1 = bad.primary_flux_ratio(f)
    # chi2 = bad.secondary_flux_ratio(f)
    # print(chi1, chi2, bad.disk_flux_ratio(f))
    # mag1 = bad.lensing_boosting_magnification(acc.time, fs=0, boosting=boosting, lensing=lensing) if bad.i!=0 else 1.0
    # mag2 = bad.lensing_boosting_magnification(acc.time, fs=1, boosting=boosting, lensing=lensing) if bad.i!=0 else 1.0
    # disk_flux = 1.0 - chi1 - chi2
    # mdot_mean = np.mean(acc.total)
    # mdot1 = np.mean(acc.primary)
    # mdot2 = np.mean(acc.secondary)
    # flux_prim = chi1 * acc.primary / mdot1  * mag1
    # flux_secd = chi2 * acc.secondary / mdot2 * mag2
    # flux_tot2 = flux_prim + flux_secd + disk_flux
    # plt.plot(yrs, flux_prim, 'C1--', label='prim')
    # plt.plot(yrs, flux_secd, 'C4--', label='secd')
    # plt.plot(yrs, flux_tot , 'k-'  , label='old tot')
    # plt.plot(yrs, flux_tot2, 'C0-' , label='new tot')
    # plt.axhline(disk_flux, color='C5', ls=':', label='cbd')
    # plt.axhline(chi1, color='C1', ls=':')
    # plt.axhline(chi2, color='C4', ls=':')
    # plt.xlim([0.0, yrs[-1]])
    # # plt.ylim([0.0, 1.2])
    # plt.ylabel(r'normalized flux, $F_\nu\ /\ \langle F_\nu^{\rm tot} \rangle$')
    # plt.xlabel('years')
    # plt.title(r'e = {:.2f}'.format(acc.ecc))
    # plt.legend()
    # plt.savefig('binlite_noramlized_flux_e07.png', dpi=400, bbox_inches='tight', pad_inches=0.05)
    # plt.show()