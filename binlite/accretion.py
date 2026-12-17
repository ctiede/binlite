import os
import numpy as np
from pathlib import Path
from importlib.resources import files
from functools import cached_property, lru_cache
from .references import DATASET_REFERENCES, export_references as _export_references


# =============================================================================
lump_period  = 5
retro_beat_p = 2


# =============================================================================
def Qfit(ecc, mass_ratio=1.0, retro=False, dataset='auto'):
    """
    Preferential accretion factor Q = <Mdot2>/<Mdot1>.
    """
    if dataset == 'auto':
        dataset = 'dorazio21' if mass_ratio == 1.0 else 'siwek23'
    if dataset == 'dorazio21':
        if mass_ratio != 1.0:
            raise ValueError("D'Orazio accretion fit requires mass_ratio=1")
        if retro:
            return 1.0
        else:  
            return (1. - (2. - ecc**2 - 2. * ecc**3)*ecc) / (1. + (2. + ecc**2) * ecc) #D'Orazio, Duffell, & Tiede 2024, Eq.4
    elif dataset == 'siwek23':
        if retro:
            raise ValueError("Unequal-mass accretion data support prograde binaries only")
        if not 0.1 <= mass_ratio <= 1.0 or not 0.0 <= ecc <= 0.8:
            raise ValueError("Unequal-mass accretion data require 0.1 <= q <= 1 and 0 <= e <= 0.8")
        qfac = float(_interp_qe_qfit()(mass_ratio, ecc))
        if not np.isfinite(qfac):
            raise ValueError("Requested parameters are outside the Siwek interpolation domain")
        return qfac
    else:
        raise ValueError("dataset must be 'auto', 'dorazio21', or 'siwek23'")


# Load files at startup/input to optimize series generation
# =============================================================================
def _load_data(filename):
    with files(__package__).joinpath('data', filename).open('r') as f:
        return np.genfromtxt(f)

data_p1_l1 = _load_data('q1_MdotP_progL1_NFourier60_sigma10P_Nt1000_makeccInput.dat')
data_p2_l1 = _load_data('q1_MdotS_progL1_NFourier60_sigma10P_Nt1000_makeccInput.dat')
data_pT_l1 = _load_data('q1_MdotTot_progL1_NFourier60_sigma10P_Nt1000_makeccInput.dat')
data_p1_l5 = _load_data('q1_MdotP_progL5_NFourier60_sigma10P_Nt1000_makeccInput.dat')
data_p2_l5 = _load_data('q1_MdotS_progL5_NFourier60_sigma10P_Nt1000_makeccInput.dat')
data_pT_l5 = _load_data('q1_MdotTot_progL5_NFourier60_sigma10P_Nt1000_makeccInput.dat')
data_r1_l2 = _load_data('q1_MdotP_RetroL2_Discoe0p8_NFourier30_sigma10P_Nt1000_makeccInput.dat')
data_r2_l2 = _load_data('q1_MdotS_RetroL2_Discoe0p8_NFourier30_sigma10P_Nt1000_makeccInput.dat')
data_rT_l2 = _load_data('q1_MdotTot_RetroL2_Discoe0p8_NFourier30_sigma10P_Nt1000_makeccInput.dat')


# (q,e)-pair accretion templates
# =============================================================================
def _external_data_path(dataset):
    """Return the directory containing externally installed datasets"""
    base = Path(os.environ.get('BINLITE_DATA_DIR', Path.home() / '.local/share/binlite'))
    return base.expanduser() / dataset

def _select_qe_pair(q, e):
    """Select the nearest available simulation."""
    q_values = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
    e_values = [0.0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8]
    special_pairs = {(0.45, 0.35), (0.65, 0.45), (0.75, 0.75), (0.85, 0.25)}
    q_data = min(q_values + [0.45, 0.65, 0.75, 0.85], key=lambda x: abs(x - q))
    if q_data == 1.0:
        e_choices = sorted(set(e_values + [0.02, 0.03, 0.04]))
    elif q_data in [0.45, 0.65, 0.75, 0.85]:
        e_choices = sorted(set(e_values + [0.25, 0.35, 0.45, 0.75]))
    else:
        e_choices = e_values
    e_data = min(e_choices, key=lambda x: abs(x - e))
    if q_data in [0.45, 0.65, 0.75, 0.85]:
        if (q_data, e_data) not in special_pairs:
            q_data = min(q_values, key=lambda x: abs(x - q))
            e_data = min(e_values, key=lambda x: abs(x - e))
    return q_data, e_data

@lru_cache(maxsize=8)
def _load_qe_data(q,e,period):
    """Load Fourier tables for matching simulation."""
    path = _external_data_path('siwek2023')
    if not path.is_dir():
        raise FileNotFoundError(
            f"Siwek dataset not found at {path}.\n "
            "Download and install the siwek23 data release, "
            "or set BINLITE_DATA_DIR to your data directory."
        )
    prefix = 'q{:03d}_e{:03d}'.format(round(100*q),round(100*e))
    suffix = '_progL{}_NFourier60_sigma10_Nt1000_makeeccInput.dat'.format(period)
    data = []
    for component in ['P','S','Tot']:
        filename = path / (prefix+'_Mdot'+component+suffix)
        if not filename.is_file():
            raise FileNotFoundError(f"Missing siwek23 coefficient file: {filename}")
        with filename.open('r') as f:
            data.append(np.loadtxt(f))
    return tuple(data)

@lru_cache(maxsize=1)
def _interp_qe_qfit():
    """Interpolate the preferential accretion ratio from Siwek et al. (2023)."""
    from scipy.interpolate import LinearNDInterpolator
    path = files(__package__).joinpath('data', 'siwek2023', 'qevals.csv')
    with path.open('r') as f:
        data = np.loadtxt(f, delimiter=',')
    return LinearNDInterpolator(data[:,[1,0]], data[:,2])


# =============================================================================
class AccretionSeries:
    """For generating mock timeseries of accretion rates onto binaries of a desired eccentricity and mass ratio
        - prograde binaries with e < 0.1 will recover additional 5-orbit features if n_orbits >= 5
          (for unequal masses, this also requires mass_ratio >= 0.2)
        - retrograde binaries with e > 0.55 will recover additional 2-orbit features if n_orbits >= 2
        - dorazio21 templates interpolate in eccentricity at mass_ratio = 1
        - siwek23 templates select the nearest available (mass_ratio, eccentricity) simulation and one Fourier snapshot
          (see Davies et al. 2026 for implementation specifics)

    Parameters
    ----------
    eccentricity:
        desired binary eccentricity for accretion series (max 0.8)
    mass_ratio (optional, default=1.0):
        binary mass ratio, M2/M1 (between 0.1 and 1.0)
    n_modes (optional, default=20):
        number of Fourier modes to be used in constructing the series (max 29)
    n_orbits (optional, default=10):
        number of orbital periods to generate
    retrograde (optional, default=False):
        whether the binary should be regarded as retrograde to the CBD (otherwise prograde assumed)
    normalize (optional, default=False):
        normalize all accretion series by the mean total accretion rate
    dataset (optional, default='auto'):
        accretion dataset: 'auto' uses dorazio21 data for mass_ratio = 1 and siwek23 data otherwise;
        'dorazio21' explicitly selects the equal-mass data, and 'siwek23' selects fixed-(q,e) prograde data
    snapshot (optional, default=None):
        index of the Fourier-coefficient snapshot for siwek23 data; None selects one at random
    seed (optional, default=None):
        random seed for reproducible siwek23 snapshot selection when snapshot is None

    Public attributes
    -----------------
    time      : values of the time associated with generated accretion series (in orbits)
    primary   : periodic accretion series for the primary component (in units of viscous feeding rate)
    secondary : periodic accretion series for the secondary component (in units of viscous feeding rate)
    total     : fitted total accretion rate series onto the binary (in units of viscous feeding rate)
    dataset   : selected data family ('dorazio21' or 'siwek23')
    data_q    : mass ratio of the selected simulation
    data_ecc  : eccentricity of the selected simulation
    snapshot_index : selected siwek23 Fourier snapshot index (None for dorazio21 data)
    """
    def __init__(self, 
                 eccentricity:float, 
                 mass_ratio:float=1.0, 
                 n_modes:int=20, 
                 n_orbits:int=10, 
                 retrograde:bool=False, 
                 normalize:bool=False, 
                 dataset:str='auto', 
                 snapshot:int=None, 
                 seed:int=None,
                 ):
        self.ecc = eccentricity
        self.q = mass_ratio
        self.modes = n_modes
        self.orbits = n_orbits
        self.is_retro = retrograde
        self.normalize = normalize
        # ---------------------------------------
        if not isinstance(n_modes, (int, np.integer)) or not 1 <= n_modes <= 29:
            raise ValueError("n_modes must be an integer between 1 and 29")
        if not isinstance(n_orbits, (int, np.integer)) or n_orbits < 1:
            raise ValueError("n_orbits must be a positive integer")
        if not 0.0 <= eccentricity <= 0.8:
            raise ValueError("eccentricity must be between 0.0 and 0.8")
        if not 0.1 <= mass_ratio <= 1.0:
            raise ValueError("mass_ratio must be between 0.1 and 1.0")
        if dataset not in ['auto', 'dorazio21', 'siwek23']:
            raise ValueError("dataset must be 'auto', 'dorazio21', or 'siwek23'")
        # ---------------------------------------
        if dataset == 'auto':
            dataset = 'dorazio21' if mass_ratio == 1.0 else 'siwek23'
        if dataset == 'dorazio21' and mass_ratio != 1.0:
            raise ValueError("D'Orazio accretion templates require mass_ratio=1")
        if dataset == 'siwek23' and retrograde:
            raise ValueError("Siwek accretion templates support prograde binaries only")
        if dataset == 'dorazio21' and (snapshot is not None or seed is not None):
            raise ValueError("snapshot and seed apply only to Siwek data")
        # ---------------------------------------
        mode = 1
        self.dataset = dataset
        self.data_q = mass_ratio
        self.data_ecc = eccentricity
        self.snapshot_index = None
        if not retrograde:
            if dataset == 'siwek23':
                self.data_q, self.data_ecc = _select_qe_pair(self.q, self.ecc)
            use_lump = (self.data_ecc < 0.1) and (n_orbits >= lump_period)
            if dataset == 'siwek23':
                use_lump = use_lump and (self.data_q >= 0.2)
            case = 'prograde_lump' if use_lump else 'prograde_nolump'
        else:
            if eccentricity > 0.79:
                self.ecc = 0.79
            if eccentricity > 0.55 and n_orbits >= retro_beat_p:
                case = 'retrograde_beat'
            else:
                case = 'retrograde_nobeat'
                mode = retro_beat_p
        self.case = case
        self.mode = mode
        # ---------------------------------------
        if dataset == 'siwek23':
            period = 5 if case == 'prograde_lump' else 1
            self.data1, self.data2, self.dataT = _load_qe_data(self.data_q, self.data_ecc, period)
            if snapshot is None:
                rng = np.random.default_rng(seed)
                snapshot = rng.integers(25, len(self.dataT))
            elif not isinstance(snapshot, (int, np.integer)) or not 25 <= snapshot < len(self.dataT):
                raise ValueError("snapshot must be a valid index >= 25")
            self.snapshot_index = int(snapshot)
            self.e_smpls = None
        else:
            if case == 'prograde_lump':
                self.data1, self.data2, self.dataT = data_p1_l5, data_p2_l5, data_pT_l5
            elif case == 'prograde_nolump':
                self.data1, self.data2, self.dataT = data_p1_l1, data_p2_l1, data_pT_l1
            else:
                self.data1, self.data2, self.dataT = data_r1_l2, data_r2_l2, data_rT_l2
            self.e_smpls = self.dataT[:,2]
            if not self.e_smpls[0] <= self.ecc <= self.e_smpls[-1]:
                raise ValueError("eccentricity is outside the available data range [{:.3f}, {:.3f}]".format(self.e_smpls[0], self.e_smpls[-1]))
        # ---------------------------------------
        if case == 'prograde_lump':
            repeats = self.orbits / lump_period
        elif case == 'retrograde_beat':
            repeats = self.orbits / retro_beat_p
        else:
            repeats = self.orbits
        self.repeats = int(repeats)
        self.remainder = repeats % 1
        self.nx = len(self.data1)
        self.x = np.linspace(0.0, 2.*np.pi, self.nx, endpoint=False)

    # Public attributes
    # -------------------------------------------------------------------------
    @property
    def time(self):
        """
        Gives a timeseries of the orbits associated to a signal of equivalent n_orbits
    
        : return : (ndarray) time in binary orbits for accretion rate/luminosity timeseries
        """
        xlong = []
        for n in range(self.repeats):
            xlong.append(self.x / 2. / np.pi + n)
        xlong = np.concatenate(xlong)
        idx = int(len(self.x) * self.remainder)
        xtra = self.x[:idx] / 2. / np.pi + self.repeats
        xlong = np.concatenate([xlong, xtra])
        if self.case == 'prograde_lump':
            return xlong * lump_period
        elif self.case == 'retrograde_beat':
            return xlong * retro_beat_p
        else:
            return xlong

    @cached_property
    def primary(self):
        """
        Gives approximate accretion rate timeseries on primary (in units of the viscous feeding rate).
    
        : return : (ndarray) periodic accretion rate timeseries
        """
        dm = self._compute_signal_mode(self.data1, self.mode)
        idx = int(len(dm) * self.remainder)
        base = np.tile(dm, self.repeats)
        return np.concatenate([base, dm[:idx]]) / self._normalization

    @cached_property
    def secondary(self):
        """
        Gives approximate accretion rate timeseries on secondary (in units of the viscous feeding rate).
    
        : return : (ndarray) periodic accretion rate timeseries
        """
        dm = self._compute_signal_mode(self.data2, self.mode)
        idx = int(len(dm) * self.remainder)
        base = np.tile(dm, self.repeats)
        return np.concatenate([base, dm[:idx]]) / self._normalization

    @cached_property
    def total(self):
        """
        Gives approximate total accretion rate timeseries onto the binary (in units of the viscous feeding rate).
    
        : return : (ndarray) periodic accretion rate timeseries
        """
        dm = self._compute_signal_mode(self.dataT, self.mode)
        idx = int(len(dm) * self.remainder)
        base = np.tile(dm, self.repeats)
        return np.concatenate([base, dm[:idx]]) / self._normalization

    @property
    def references(self):
        """Citation keys for the publications associated with the accretion timeseries data"""
        return DATASET_REFERENCES[self.dataset + '_' + self.case]

    # Internal methods
    # -------------------------------------------------------------------------
    @cached_property
    def _normalization(self):
        if self.normalize:
            dm = self._compute_signal_mode(self.dataT, self.mode)
            return np.mean(dm)
        else:
            return 1.0
    
    def _compute_signal_mode(self, data, m):
        fs = []
        n = self.modes
        if self.dataset == 'siwek23':
            i = self.snapshot_index
            ae = data[i][3]
            fe = 2. * data[i][5:5+2*n]
        else:
            i1 = min(np.searchsorted(self.e_smpls, self.ecc, side='right') - 1, len(self.e_smpls) - 2)
            i0 = i1 + 1
            e1 = self.e_smpls[i1]
            e0 = self.e_smpls[i0]
            a1 = data[i1][3]
            a0 = data[i0][3]
            ae = ((self.ecc - e0) * a1 + (e1 - self.ecc) * a0) / (e1 - e0)
            f1 = 2. * data[i1][5:5+2*n]
            f0 = 2. * data[i0][5:5+2*n]
            fe = ((self.ecc - e0) * f1 + (e1 - self.ecc) * f0) / (e1 - e0)
        for i in range(self.nx):
            f = ae
            for jj in range(n):
                f += fe[2*jj] * np.cos((jj+1) * self.x[i] / m) + fe[2*jj+1] * np.sin((jj+1) * self.x[i] / m)
            fs.append(f)
        return np.array(fs)


# Direct user callable functions
# =============================================================================
def orbits(eccentricity:float, mass_ratio:float=1.0, n_modes:int=20, n_orbits:int=10, retrograde:bool=False, normalize:bool=False, dataset:str='auto', snapshot:int=None, seed:int=None):
    return AccretionSeries(eccentricity, 
                           mass_ratio=mass_ratio, 
                           n_modes=n_modes, 
                           n_orbits=n_orbits, 
                           retrograde=retrograde, 
                           normalize=normalize, 
                           dataset=dataset, 
                           snapshot=snapshot, 
                           seed=seed
                          ).time

def primary(eccentricity:float, mass_ratio:float=1.0, n_modes:int=20, n_orbits:int=10, retrograde:bool=False, normalize:bool=False, dataset:str='auto', snapshot:int=None, seed:int=None):
    return AccretionSeries(eccentricity, 
                           mass_ratio=mass_ratio, 
                           n_modes=n_modes, 
                           n_orbits=n_orbits, 
                           retrograde=retrograde, 
                           normalize=normalize, 
                           dataset=dataset, 
                           snapshot=snapshot, 
                           seed=seed
                          ).primary

def secondary(eccentricity:float, mass_ratio:float=1.0, n_modes:int=20, n_orbits:int=10, retrograde:bool=False, normalize:bool=False, dataset:str='auto', snapshot:int=None, seed:int=None):
    return AccretionSeries(eccentricity, 
                           mass_ratio=mass_ratio, 
                           n_modes=n_modes, 
                           n_orbits=n_orbits, 
                           retrograde=retrograde, 
                           normalize=normalize, 
                           dataset=dataset, 
                           snapshot=snapshot, 
                           seed=seed
                          ).secondary

def total(eccentricity:float, mass_ratio:float=1.0, n_modes:int=20, n_orbits:int=10, retrograde:bool=False, normalize:bool=False, dataset:str='auto', snapshot:int=None, seed:int=None):
    return AccretionSeries(eccentricity, 
                           mass_ratio=mass_ratio, 
                           n_modes=n_modes, 
                           n_orbits=n_orbits, 
                           retrograde=retrograde, 
                           normalize=normalize, 
                           dataset=dataset, 
                           snapshot=snapshot, 
                           seed=seed
                          ).total

# -----------------------------------------------------------------------------
def export_references(filename, acc):
    """Export BibTeX references associated with an AccretionSeries object"""
    return _export_references(filename, acc)


# To test script by running the module as a script: python -m binlite.accretion
#  - Generates plots to compare with Figs. 2 & 4
#    in D'Orazio, Duffell & Tiede (2024)
#  - requires extra matplotlib dependency
# =============================================================================
if __name__ == '__main__':
    import matplotlib.pyplot as plt
    def plot_series(ax, ts):
        ax.plot(ts.time, ts.primary  , ls="--", c='tab:orange'   , lw=2, label='primary')
        ax.plot(ts.time, ts.secondary, ls="--", c='rebeccapurple', lw=2, label='secondary')
        ax.plot(ts.time, ts.total    , ls="--", c='black'        , lw=2, label='total')
        ax.xaxis.grid(True)
        ax.set_xlabel(r'Orbits')
        ax.set_ylabel(r'$\dot{M} / \dot{M}_0$')
        ax.set_title(r'e = {:.2f}, {:}'.format(ts.ecc, "Retrograde" if ts.is_retro else "Prograde"))
    for x in np.arange(0.1, 0.9, 0.2):
        print('ecc : {:.2f}'.format(x))
        fig, [ax1, ax2] = plt.subplots(1, 2, sharey=True, figsize=[8,4])
        plot_series(ax1, AccretionSeries(x, n_modes=29, n_orbits=5, retrograde=False, normalize=True))
        plot_series(ax2, AccretionSeries(x, n_modes=29, n_orbits=5, retrograde=True , normalize=True))
        for ax in [ax1, ax2]:
            ax.set_xlim([0.0, 4.0])
            ax.set_ylim([0.0, 4.0])
        plt.legend()
        plt.tight_layout()
        plt.show()
        plt.close()
    plot_series(plt.subplot(), AccretionSeries(0.01, n_modes=29, n_orbits=10, retrograde=False))
    plt.show()
