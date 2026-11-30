.. _edrixsanddocker:

*********************
EDRIXS and Docker
*********************

Run EDRIXS in a Docker container
--------------------------------

We publish a Docker image containing EDRIXS, OpenMPI, complex PETSc/SLEPc,
IPython, and JupyterLab, built from a locked conda-forge environment, so you do
not need to install them yourself. It is the recommended way to use the full
PETSc version of EDRIXS on Windows, and it works on any OS where
`Docker <https://www.docker.com/>`_ is available. The image is published for
AMD64 and ARM64 systems.

The ``latest`` tag tracks the most recent stable release. For reproducible
work, pin a release tag such as ``edrixs/edrixs:v0.3.0``. Available tags are
listed on `Docker Hub <https://hub.docker.com/r/edrixs/edrixs/tags>`_.

Follow these steps to use the image:

1. Install `Docker <https://www.docker.com/>`_ and start it.

2. Create a directory to store your notebooks and data, and in it create a
   file called ``docker-compose.yml`` with the following contents::

       services:
         edrixs-jupyter:
           image: edrixs/edrixs:latest
           user: "${UID:-1000}:${GID:-1000}"
           environment:
             HOME: /tmp
           volumes:
             - ./:/home/rixs
           working_dir: /home/rixs
           ports:
             - 8888:8888
           command: jupyter lab --ip=0.0.0.0 --port=8888 --no-browser
         edrixs-shell:
           image: edrixs/edrixs:latest
           user: "${UID:-1000}:${GID:-1000}"
           environment:
             HOME: /tmp
           volumes:
             - ./:/home/rixs
           working_dir: /home/rixs
           command: bash

   Your directory is mounted at ``/home/rixs`` inside the container, so files
   you save there persist after the container stops. The ``user`` line runs the
   container with your user and group IDs so that it can write to the
   directory.

3. **Linux only:** if your user or group ID is not 1000 (check with
   ``id -u`` and ``id -g``), record them in a ``.env`` file next to
   ``docker-compose.yml``::

       echo "UID=$(id -u)" > .env
       echo "GID=$(id -g)" >> .env

   This is not needed with Docker Desktop on macOS or Windows.

4. Start JupyterLab::

       docker compose up edrixs-jupyter

   Open the ``http://127.0.0.1:8888/lab?token=...`` URL that it prints to
   connect to the Jupyter session. Stop it with ``Ctrl+C``.

5. To open a bash shell in the container instead, run::

       docker compose run --rm edrixs-shell

   From the shell, run ``ipython`` for an interactive Python session, or run
   scripts in parallel with MPI, for example::

       mpirun -np 2 python my_script.py

The image also contains the EDRIXS examples. To copy them into your directory,
run ``cp -r /home/mambauser/examples .`` from the container shell.


Use the Docker image as a Dev Container
---------------------------------------

You can use the EDRIXS Docker image as a `Dev Container
<https://containers.readthedocs.io/>`_ in VS Code or GitHub Codespaces without
cloning the full repository. Create a file ``.devcontainer/devcontainer.json``
in your project with the following contents ::

    {
        "name": "edrixs",
        "image": "edrixs/edrixs:latest"
    }

Open the project in VS Code with the `Dev Containers
<https://marketplace.visualstudio.com/items?itemName=ms-vscode-remote.remote-containers>`_
extension installed and choose **Reopen in Container** when prompted.

See :ref:`devcontainer` for more details on using Dev Containers with EDRIXS.

Sharing your code
-----------------

Using Docker is a nice way to straightforwardly share your code with others. The standard way to specify which Docker image is needed to run your code is to include a file named ``Dockerfile`` with the following contents ::

    FROM edrixs/edrixs

You might like to checkout the `jupyter-repo2docker
<https://repo2docker.readthedocs.io/en/latest/>`_ project, which helps automate the process of building and connecting to docker images. The `mybinder <https://mybinder.org/>`_ project might also be helpful as this will open a github repository of notebooks in an executable environment, making your code immediately reproducible by anyone, anywhere.
