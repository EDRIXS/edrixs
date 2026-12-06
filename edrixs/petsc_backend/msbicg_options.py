"""Option registry for the PETSc MSBiCG RIXS solver.

"""

from __future__ import annotations

from math import isfinite
from numbers import Integral, Real

from .._backend_options import OptionSpec, positive_integer, positive_real, validate_backend_kws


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


SEED_POSITIONS = ('first', 'central', 'last')


def _seed(value, label):
    """Require a named position in the batch or a zero-based index into it."""
    message = "{} must be one of {} or a nonnegative integer".format(label, SEED_POSITIONS)
    if isinstance(value, str):
        if value not in SEED_POSITIONS:
            raise ValueError(message)
    elif isinstance(value, bool) or not isinstance(value, Integral):
        raise TypeError(message)
    elif value < 0:
        raise ValueError(message)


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
        1e-8,
        'Maximum absolute residual norm for every shifted system.',
        positive_real,
    ),
    'linsys_maxiter': OptionSpec(
        2000, 'Maximum MSBiCG iterations in one pass.', positive_integer,
    ),
    'max_reseeds': OptionSpec(
        5, 'Number of restarts from zero with the worst unresolved shift as new seed.',
        _nonnegative_integer,
    ),
    'seed': OptionSpec(
        'central',
        "Incident energy that seeds the shared recurrence of each batch: 'first', "
        "'central' or 'last' in the batch, or an integer zero-based position within "
        'every batch (not an index into ominc). An integer must be less than '
        'batch_size; a shorter final batch uses its last energy instead. Seed '
        'near the pole if the spectrum has essentially one; with many poles, '
        'consider the highest incident energy.',
        _seed,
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
        'incident energies of a batch advance together, one BV.matMult per step).',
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
