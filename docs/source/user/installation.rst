.. _installation:

Installation
============

EDRIXS supports three :ref:`backends <backend>`: Dense, SciPy, and PETSc.
Each uses different matrix representations and numerical methods, with its own
dependencies.

**The most powerful version of EDRIXS uses the PETSc backend**, which
distributes operator construction, diagonalization, and spectra over MPI and is
needed for large problems. PETSc requires complex PETSc and SLEPc libraries,
their Python bindings, and MPI. These install only on **Linux and macOS**.

We recommend these installation options in order of preference:

1. On Linux or macOS, :ref:`install with conda-forge <conda-installation>`.
2. On Windows, use the :ref:`EDRIXS Docker image <edrixsanddocker>` to run
   the PETSc backend in a container.
3. For smaller problems on Windows, :ref:`install with pip <pip-installation>`
   to use the Dense and SciPy backends without PETSc.

.. _conda-installation:

Linux and macOS: conda-forge installation with PETSc
-----------------------------------------------------

Create an environment for the conda-forge package::

    conda create -n edrixs -c conda-forge --strict-channel-priority edrixs
    conda activate edrixs

Use ``backend='petsc'`` when building operators for the PETSc backend.

.. _pip-installation:

Lighter pip installation without PETSc
--------------------------------------

For a lighter installation on Linux or macOS::

    python3 -m venv .venv
    source .venv/bin/activate
    python -m pip install edrixs

On Windows, in PowerShell::

    py -m venv .venv
    .venv\Scripts\Activate.ps1
    python -m pip install edrixs

Verify the installation
-----------------------

After a conda or pip installation, activate the environment and check that
EDRIXS can read its atomic data::

    python -c "import edrixs; edrixs.get_atom_data('Ni', '3d', 8); print('EDRIXS OK')"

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
