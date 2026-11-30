.. _installation:

Installation
============

Conda-forge installation
------------------------

On Linux or macOS, create an environment for the conda-forge package::

    conda create -n edrixs -c conda-forge --strict-channel-priority edrixs
    conda activate edrixs

The conda-forge release may lag behind the source checkout. The PETSc backend
requires compatible complex PETSc and SLEPc libraries, their Python bindings,
and MPI. Use ``backend='petsc'`` when building operators for that backend.

Dense and SciPy installation
----------------------------

On Windows, Linux, or macOS, create a Python virtual environment and install
the package. On Linux or macOS::

    python3 -m venv .venv
    source .venv/bin/activate
    python -m pip install edrixs

On Windows, in PowerShell::

    py -m venv .venv
    .venv\Scripts\Activate.ps1
    python -m pip install edrixs

This provides the Dense and SciPy backends without PETSc or MPI. PETSc support
requires a separately provisioned compatible PETSc/SLEPc environment.

Verify the installation
-----------------------

With the environment activated, check that EDRIXS can read its atomic data::

    python -c "import edrixs; edrixs.get_atom_data('Ni', '3d', 8); print('EDRIXS OK')"

.. _pixidev:

Development with Pixi
---------------------

From a source checkout, ``pixi run test`` uses the default PETSc environment
on Linux or macOS. ``pixi run -e core test`` uses the lighter environment,
including on Windows. The conda-forge feedstock update for the new package is
a separate release task.
