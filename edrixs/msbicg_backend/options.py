"""Option registry for the PETSc MSBiCG RIXS solver.

"""

from __future__ import annotations

from math import isfinite
from numbers import Integral, Real

from .._backend_options import OptionSpec, positive_integer, validate_backend_kws


def _fraction(value, label):
    """Require a real number strictly between zero and one."""
    if isinstance(value, bool) or not isinstance(value, Real):
        raise TypeError("{} must be a real number with 0<value<1".format(label))
    if not isfinite(value) or not 0 < value < 1:
        raise ValueError("{} must satisfy 0<value<1".format(label))


def _nonnegative_integer(value, label):
    if isinstance(value, bool) or not isinstance(value, Integral):
        raise TypeError("{} must be a nonnegative integer".format(label))
    if value < 0:
        raise ValueError("{} must be a nonnegative integer".format(label))


def _choice(*choices):
    def validate(value, label):
        if not isinstance(value, str):
            raise TypeError("{} must be one of {}".format(label, choices))
        if value not in choices:
            raise ValueError("{} must be one of {}".format(label, choices))
    return validate


def _optional_list(value, label):
    if value is not None and not isinstance(value, list):
        raise TypeError("{} must be a list or None".format(label))


RIXS_OPTIONS = {
    'mode': OptionSpec(
        'auto',
        "Seed recurrence: 'bicg' (general, two H products per step), 'cocg' "
        "(real symmetric H and real source, one product per step), or 'auto'.",
        _choice('auto', 'bicg', 'cocg'),
    ),
    'linsys_tol': OptionSpec(
        1e-10,
        'Accepted TRUE relative residual ||b - (z - H) x|| / ||b|| of every '
        'intermediate state (relative, unlike the absolute linsys_tol of the '
        'PETSc backend).',
        _fraction,
    ),
    'linsys_maxiter': OptionSpec(
        2000, 'Maximum MSBiCG iterations in one pass.', positive_integer,
    ),
    'max_reseeds': OptionSpec(
        5, 'Number of restarts from zero with the worst unresolved shift as new seed.',
        _nonnegative_integer,
    ),
    'seed': OptionSpec(
        0,
        'Seed shift inside each incident batch: 0 selects the middle, a positive '
        'value is a 1-based position (clamped for a shorter last batch).',
        _nonnegative_integer,
    ),
    'breakdown_tol': OptionSpec(
        1e-14, 'Relative threshold for unsafe recurrence denominators.', _fraction,
    ),
    'batch_size': OptionSpec(
        16,
        'Incident energies per shared MSBiCG recurrence (and per batched Lanczos '
        'block). Memory per process is about 3 x local rows x batch_size complex '
        'numbers; set it to len(ominc) if that fits.',
        positive_integer,
    ),
    'nkryl': OptionSpec(
        200,
        'Maximum Krylov dimension of the batched energy-loss Lanczos (all '
        'incident energies of a batch advance together, one MatMatMult per step).',
        positive_integer,
    ),
    'diagnostics': OptionSpec(
        None,
        'Optional list; one dictionary per MSBiCG recurrence is appended (mode, '
        'iterations, matvecs, true residuals, passes).',
        _optional_list,
    ),
}

OPTIONS = {'rixs': RIXS_OPTIONS}


def validate_options(operation, backend_kws):
    """Validate options for a PETSc MSBiCG operation."""
    return validate_backend_kws('msbicg', operation, backend_kws, OPTIONS)
