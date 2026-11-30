============
Contributing
============

Contributions are welcome, and they are greatly appreciated! Every
little bit helps, and credit will always be given.

You can contribute in many ways:

Types of Contributions
----------------------

Report Bugs
~~~~~~~~~~~

Report bugs at https://github.com/EDRIXS/edrixs/issues.

If you are reporting a bug, please include:

* Any details about your local setup that might be helpful in troubleshooting.
* Detailed steps to reproduce the bug.

Fix Bugs
~~~~~~~~

Look through the GitHub issues for bugs. Anything tagged with "bug"
is open to whoever wants to implement it.

Implement Features
~~~~~~~~~~~~~~~~~~

Look through the GitHub issues for features. Anything tagged with "feature"
is open to whoever wants to implement it.

Write Documentation
~~~~~~~~~~~~~~~~~~~

edrixs could always use more documentation, whether
as part of the official edrixs docs, in docstrings,
or even on the web in blog posts, articles, and such.

Submit Feedback
~~~~~~~~~~~~~~~

The best way to send feedback is to file an issue at
https://github.com/EDRIXS/edrixs/issues.

If you are proposing a feature:

* Explain in detail how it would work.
* Keep the scope as narrow as possible, to make it easier to implement.
* Remember that this is a volunteer-driven project, and that contributions
  are welcome :)

Get Started!
------------

Ready to contribute? Here's how to set up ``edrixs`` for local development.

1. Fork the ``EDRIXS/edrixs`` repository on GitHub.

2. Clone your fork locally::

    $ git clone git@github.com:your_name_here/edrixs.git
    $ cd edrixs

3. Install `Pixi <https://pixi.sh>`_ and create the locked development
   environment, following the `development instructions
   <https://edrixs.github.io/edrixs/dev/user/installation.html#pixidev>`_::

    $ pixi install --locked
    $ pixi run test

4. Create a branch for local development::

    $ git switch -c name-of-your-bugfix-or-feature

   Now you can make your changes locally.

5. Install the pre-commit hooks, which run the lint checks on each commit::

    $ pixi run -e lint lint-install

6. When you are done making changes, run the lint checks, tests, and
   documentation build::

    $ pixi run -e lint lint
    $ pixi run test
    $ pixi run -e docs docs

7. Commit your changes and push your branch to GitHub::

    $ git add .
    $ git commit -m "Your detailed description of your changes."
    $ git push origin name-of-your-bugfix-or-feature

8. Submit a pull request through the GitHub website.

Pull Request Guidelines
-----------------------

Before you submit a pull request, check that it meets these guidelines:

1. The pull request should include tests.
2. If the pull request adds functionality, the docs should be updated. Put
   your new functionality into a function with a docstring, and add the
   feature to the list in README.rst.
3. The pull request should work with the supported Python versions. EDRIXS
   requires Python 3.10 or newer, and the continuous-integration matrix
   currently tests Python 3.10 through 3.14. Check the GitHub Actions results
   at https://github.com/EDRIXS/edrixs/actions and make sure all required jobs
   pass.
