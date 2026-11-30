from importlib.metadata import PackageNotFoundError as _PackageNotFoundError
from importlib.metadata import version as _version

try:
    __version__ = _version("edrixs")
except _PackageNotFoundError:  # running from a source tree without installation
    __version__ = "0.0.0+unknown"
del _PackageNotFoundError, _version

from .angular_momentum import *
from .basis_transform import *
from .coulomb_utensor import *
from .fit_hyb import *
from .fock_basis import *
from .iostream import *
from .manybody_operator import *
from .models import *
from .photon_transition import *
from .poles import *
from .plot_spectrum import *
from .rixs_utils import *
from .soc import *
from .utils import *
from .wannier_ham import *
from .solvers import *
