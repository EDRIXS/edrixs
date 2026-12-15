.. _installation:

Installation
============

EDRIXS supports three :ref:`backends <backend>`: Dense, SciPy, and PETSc.
Each uses different matrix representations and numerical methods, with its own
dependencies.

**The most powerful version of EDRIXS uses the PETSc backend**, which
distributes operator construction, diagonalization, and spectra over MPI and is
needed for large problems. The PETSc backend requires PETSc, SLEPc, petsc4py, and
slepc4py 3.24 or newer, with double-precision complex scalars and MPI.
These install only on **Linux and macOS**.

We recommend these installation options in order of preference:

1. On Linux or macOS, :ref:`install from conda-forge with conda or Pixi
   <conda-installation>`.
2. On Windows, use the :ref:`EDRIXS Docker image <edrixsanddocker>` to run
   the PETSc backend in a container.
3. For smaller problems on Windows, :ref:`install with pip <pip-installation>`
   to use the Dense and SciPy backends without PETSc.

.. _conda-installation:

Linux and macOS: conda-forge installation with PETSc
-----------------------------------------------------

With conda, create and activate an EDRIXS environment::

    conda create -n edrixs -c conda-forge --strict-channel-priority edrixs
    conda activate edrixs

With Pixi, start a project using the conda-forge channel::

    pixi init --channel conda-forge edrixs-project
    cd edrixs-project

From that directory, or from an existing Pixi workspace that uses conda-forge,
add EDRIXS and open a shell in the environment::

    pixi add edrixs
    pixi shell

Use ``backend='petsc'`` when building operators for the PETSc backend.

.. _pip-installation:

Lighter pip installation without PETSc
--------------------------------------

On Windows, in PowerShell::

    py -m venv .venv
    .venv\Scripts\Activate.ps1
    python -m pip install edrixs

.. _pixidev:

Development with Pixi
---------------------

Development is supported only on Linux and macOS. `Pixi <https://pixi.sh>`_
manages a locked, reproducible development environment for a source checkout.
Follow the `Pixi installation instructions <https://pixi.prefix.dev/dev/installation/>`_,
then clone EDRIXS and change into the checkout::

    git clone https://github.com/EDRIXS/edrixs.git
    cd edrixs

Pixi reads ``pixi.toml`` from the checkout. To associate a Pixi environment
with the folder, run, from inside it::

    pixi install --locked

This creates the environment in a ``.pixi`` directory inside the checkout and
installs EDRIXS from the checkout in editable mode, so your source changes take
effect without reinstalling. ``--locked`` installs the exact versions recorded
in ``pixi.lock``. The default environment includes PETSc, SLEPc, and MPI.

Run commands in the environment with ``pixi run``, or start a shell with the
environment activated with ``pixi shell``::

    pixi run test    # run the test suite
    pixi shell       # open a shell with the environment activated

Other environments are defined in ``pixi.toml``. For example,
``pixi run -e docs docs`` builds the documentation.
