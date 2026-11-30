.. _installation:

Installation
============

EDRIXS can run its calculations with three backends: Dense, SciPy, and PETSc.
**The most powerful version of EDRIXS uses the PETSc backend**, which
distributes operator construction, diagonalization, and spectra over MPI and is
needed for large problems. PETSc requires complex PETSc and SLEPc libraries,
their Python bindings, and MPI. These install only on **Linux and macOS**.

Choose an installation as follows:

* **Linux or macOS:** install with conda-forge to get the PETSc backend.
* **Windows:** use the :ref:`EDRIXS Docker image <edrixsanddocker>`, which
  includes PETSc, SLEPc, and MPI.
* **Any OS, without PETSc:** use ``pip`` for a lighter installation that has
  only the Dense and SciPy backends.

Linux and macOS: conda-forge installation with PETSc
-----------------------------------------------------

Create an environment for the conda-forge package::

    conda create -n edrixs -c conda-forge --strict-channel-priority edrixs
    conda activate edrixs

Use ``backend='petsc'`` when building operators for the PETSc backend.

Windows: use Docker
-------------------

PETSc does not install natively on Windows. To use the full PETSc version of
EDRIXS on Windows, install `Docker <https://www.docker.com/>`_ and follow
:ref:`edrixsanddocker`. The image provides EDRIXS, OpenMPI, complex
PETSc/SLEPc, IPython, and JupyterLab.

Lighter pip installation without PETSc
--------------------------------------

If you do not need the PETSc backend, you can install EDRIXS with ``pip`` on
Windows, Linux, or macOS. This provides only the Dense and SciPy backends,
without PETSc or MPI, so it is suited to smaller problems. On Linux or macOS::

    python3 -m venv .venv
    source .venv/bin/activate
    python -m pip install edrixs

On Windows, in PowerShell::

    py -m venv .venv
    .venv\Scripts\Activate.ps1
    python -m pip install edrixs

Verify the installation
-----------------------

With the environment activated, check that EDRIXS can read its atomic data::

    python -c "import edrixs; edrixs.get_atom_data('Ni', '3d', 8); print('EDRIXS OK')"

.. _pixidev:

Development with Pixi
---------------------

Development is supported only on Linux and macOS. `Pixi <https://pixi.sh>`_
manages a locked, reproducible development environment for a source checkout.
Install Pixi following the instructions on its website, then clone EDRIXS and
change into the checkout::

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
