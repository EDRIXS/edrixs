.. _conventions:

***********
Conventions
***********

This page summarizes the conventions used in EDRIXS: units and naming,
orbital orderings and single-particle bases, Fock-state encoding, and the
geometry, polarization, and broadening used to calculate spectra. The
:ref:`introduction` describes the interface, and the
:ref:`pedagogical examples <examples>` explore the underlying physics in
more detail.

Energies and naming
===================

* **Electron and hole language.** EDRIXS uses electron language by default.
* **Units.** All energies are in **eV**.
* **Initial and intermediate states.** Throughout EDRIXS, an ``_i`` suffix
  labels the initial and final states, which have no core hole, while ``_n``
  labels the intermediate state, which has one. Thus, ``emat_i``, ``umat_i``,
  ``basis_i``, and ``hmat_i`` describe the problem without a core hole, while
  ``emat_n``, ``umat_n``, ``basis_n``, and ``hmat_n`` describe the problem
  with a core hole.
* **Coulomb interactions.** These interactions are parameterized using
  Slater integrals. EDRIXS provides Hartree-Fock values for these integrals
  through :func:`~edrixs.utils.get_atom_data` and conversions between Slater
  integrals and the common :math:`U`, :math:`J`, :math:`U_d`, and :math:`J_H`
  parameterizations through functions such as
  :func:`~edrixs.utils.UdJH_to_F0F2F4` and
  :func:`~edrixs.utils.F0F2F4_to_UdJH`. The Hartree-Fock values are usually
  **scaled down** to 70-90% of their atomic values to approximate screening in
  the solid.
* **Core-level energies.** The absolute energy of a core level is not defined
  by the calculation. The resonance position is set through
  ``shell_level`` (or ``c_level``) together with an offset chosen to match
  experiment.

Core orbitals and energy shifts
===============================

EDRIXS model constructors include the core orbitals in the initial Fock space.
Because these orbitals are fully occupied, including them changes the state
labels without increasing the number of states. This convention avoids the
energy corrections needed when filled core orbitals are omitted and simplifies
the construction of transition operators.

Numerical diagonalization can lose precision when the diagonal entries have a
large common energy offset.
For this reason, model constructors also return an energy offset, ``shift``.
It is the number of core spin-orbitals multiplied by their common shell-level
energy, excluding Coulomb and spin-orbit contributions. For example,
``model_1v1c(('d', 'p'), shell_level=(0.0, -857.6))`` returns
``shift = 6 * (-857.6)`` eV. It is zero when the core shell level is zero.
Passing it to :func:`~edrixs.solvers.ed` with the dense, SciPy, or PETSc backend subtracts
the offset from the Hamiltonian diagonal before diagonalization and restores
it to the returned eigenvalues. This preserves the physics while reducing
numerical errors caused by subtracting large, nearly equal numbers.

When computing XAS or RIXS, the relevant resonant denominator is absorbed
into the matrix prior to the matrix operations, so a separate ``shift`` is
not needed.

.. _orbital_ordering:

Default orbital ordering and single-particle bases
==================================================

Unless specified otherwise, EDRIXS uses these orderings.

* **Spin:** interleaved, ``up, dn, up, dn, ...``.
* **Complex spherical harmonics** :math:`Y_l^m`: ``m = -l, -l+1, ..., l-1, l``.
* **Real spherical harmonics** (the Wannier90 ordering):

  - ``p``:  :math:`p_x, p_y, p_z`
  - ``d``:  :math:`d_{3z^2-r^2}, d_{xz}, d_{yz}, d_{x^2-y^2}, d_{xy}`
  - ``t2g``:  :math:`d_{xz}, d_{yz}, d_{xy}`
  - ``f``:  :math:`f_{z^3}, f_{xz^2}, f_{yz^2}, f_{z(x^2-y^2)}, f_{xyz},
    f_{x(x^2-3y^2)}, f_{y(3x^2-y^2)}`

* :math:`\lvert j, j_z \rangle` **basis** (SOC diagonal): the
  :math:`j = l-1/2` block first, then the :math:`j = l+1/2` block, each ordered
  :math:`-j, -j+1, ..., j`.

The **default single-particle basis used to define the Fock basis** is:

* complex spherical harmonics for ``p``, ``d``, and ``f``, and an effective
  :math:`l=1` complex basis for ``t2g``;
* the :math:`\lvert j, j_z \rangle` basis for ``p12``, ``p32``, ``d32``,
  ``d52``, ``f52``, and ``f72``.

The three ``t2g`` orbitals are represented using an effective :math:`l=1`
space, like a ``p`` shell. In EDRIXS's transformation convention,
``(d_xz, d_yz, d_xy)`` correspond to ``(p_y, p_x, p_z)``. Thus the ``p`` and
``t2g`` change-of-basis matrices differ by the order of their first two real
orbitals. The ``t2g`` orbitals remain a subset of the physical :math:`d` shell:
the projected orbital angular momentum has the opposite sign to an ordinary
:math:`l=1` shell, as accounted for by EDRIXS's ``t2g`` spin-orbit and
orbital-field terms. Use ``tmat_c2r('t2g')`` for this effective three-orbital
space and ``tmat_c2r('d')`` for the full five-orbital shell.

Helper functions that return matrices or tensors -- ``get_umat_slater``,
``get_trans_oper``, and all the ``cf_*`` crystal-field helpers such as
``cf_cubic_d``, ``cf_trigonal_d``, and ``cf_cubic_f`` -- return them **in this
default basis**.

.. important::

   You may express :code:`emat` and :code:`umat` in any single-particle basis,
   but everything entering the Hamiltonian must be expressed in that
   *same* basis. Transform one-body matrices with
   :func:`~edrixs.basis_transform.cb_op` and Coulomb tensors with
   :func:`~edrixs.basis_transform.transform_utensor`. The recommended
   practice is to keep the default basis and only transform the extra matrices
   you supply (for example, a crystal-field matrix) into it. ``cb_op`` applies

   .. math::

      \hat{O}^{\prime} = T^{\dagger}\, \hat{O}\, T ,

   Use ``T = edrixs.tmat_c2r('d', ispin=True)`` to transform from complex to
   real harmonics, or ``edrixs.tmat_r2c`` for the reverse transformation.

.. _fock-basis-conventions:

Fock basis
==========

A Fock state specifies which single-particle spin-orbitals contain electrons.
Each orbital is either occupied (1) or empty (0). EDRIXS stores this string as
an integer, with orbital indices running **from right to left** in its binary
representation: orbital 0 is the rightmost, least significant bit.

For example, two electrons in orbitals 0 and 2 of a four-orbital space give
binary ``0101``, or integer ``5 = 2**0 + 2**2``. If written as an occupation
list indexed by orbital, the same state is ``[1, 0, 1, 0]``: such a list starts
with orbital 0 on the left. The integer labels a configuration; its position
in the basis determines the corresponding matrix row or column.

The EDRIXS convention is to list the valence orbitals before the core orbitals.
The initial basis includes a filled core, and the intermediate basis includes
one core hole.

Use :func:`edrixs.get_basis <edrixs.fock_basis.get_basis>` to construct a
Fock basis. Supply one ``(norb, nocc)`` pair per group with a fixed electron
count. ``norb`` counts spin-orbitals and ``nocc`` counts electrons.
For ionic Ni :math:`3d^8` with a :math:`2p` core::

    basis_i = edrixs.get_basis(10, 8, 6, 6)  # 3d^8 2p^6
    basis_n = edrixs.get_basis(10, 9, 6, 5)  # 3d^9 2p^5

A group can span several physical shells. ``model_2v1c`` combines both
valence shells into one group so electrons can move between them. The core
forms a second group. Anderson impurity models likewise group impurity and
bath orbitals together.

Pass the returned basis directly to :func:`~edrixs.solvers.build_op`.
By default, ``get_basis`` uses ``method='combinadic'`` and computes the
mapping between determinants and matrix indices on demand. Pass
``method='explicit'`` to store the determinants in the same order. With
either method, ``basis.decode(i)`` returns the integer determinant at index
``i`` and ``basis.encode(state)`` returns its index.

In some calculations, the Fock space contains many high-energy configurations
whose contribution to the quantities of interest is negligible. Excluding
these configurations can reduce the computational cost; check convergence
as the restriction is relaxed to establish the accuracy of this approximation.

To limit the occupation of selected spin-orbitals, pass ``orbitals`` to
``get_basis`` with either or both of the inclusive bounds ``min_electrons``
and ``max_electrons``. Consider 13 electrons in ten impurity spin-orbitals
(indices 0--9) and ten ligand spin-orbitals (indices 10--19). Keeping at
most two ligand holes requires at least eight ligand electrons::

    restricted = edrixs.get_basis(
        20, 13, orbitals=range(10, 20), min_electrons=8
    )
    # len(restricted) == 13560

The impurity and ligand are orbital groups. Each allowed pair of electron
counts defines an occupation sector. The three sectors have (impurity, ligand)
occupations (3, 10), (4, 9), and (5, 8). The basis is their direct sum, in
that order. Combinadic construction enumerates just the allowed occupation
sectors. Explicit construction stores the retained determinants in the same
sector order.
Since the total electron count is fixed, ``orbitals=range(10), max_electrons=5``
selects the same set of determinants by bounding the impurity occupation.
To impose another occupation bound on an existing basis, use
:func:`~edrixs.fock_basis.restrict_fock_basis`. Its explicit mode preserves
the order of its input. Orbital selections use physical spin-orbital indices.

To group the retained states by spin projection, supply one integer label
per physical spin-orbital. For alternating up and down spins, use twice
the spin projection to obtain integer keys::

    by_sz = edrixs.get_fock_basis_by_NSz(20, 13, [1, -1] * 10, basis=restricted)

The projection helper visits each retained determinant once and returns
explicit lists, in the order of ``restricted``. Empty sectors have empty lists.
The orbital, total angular momentum and joint orbital/spin projection helpers
accept the same ``basis=`` keyword.
Pass ``restricted`` to :func:`~edrixs.solvers.build_op` or
:func:`~edrixs.solvers.get_ops` to construct operators in that space.

Spectral conventions
====================

.. figure:: /_static/geometry.png
   :width: 90%
   :align: center
   :alt: Incident and outgoing beams, polarizations, and angles at the sample.

   Scattering geometry. ``thin`` and ``thout`` are
   :math:`\theta_{in}` and :math:`\theta_{out}`; ``phi`` is :math:`\phi`.
   Linear polarization angles correspond to :math:`\alpha` and :math:`\beta`.

* **Geometry** follows Figure 1 of Y. Wang *et al.*,
  `Comput. Phys. Commun. 243, 151 (2019)
  <https://doi.org/10.1016/j.cpc.2019.04.018>`_. The incident and scattered
  beam angles are set by ``thin`` and ``thout``, and the azimuth by ``phi``.
  All angles are in radians and relative to the sample axes. By default, the
  crystal-field :math:`x, y, z` axes coincide with the lab frame; use
  ``loc_axis`` (model) or ``scatter_axis`` (solver) to change this.
* **Polarization** is given as a list of channels. For XAS, each entry is
  ``(kind, angle)`` with ``kind`` one of ``'linear'``, ``'left'``, ``'right'``
  or ``'isotropic'`` (the last for powders).  For RIXS each entry is a 4-tuple
  ``(in_kind, in_angle, out_kind, out_angle)``, where each kind is ``'linear'``,
  ``'left'``, or ``'right'``; sum the two outgoing channels when the experiment
  does not resolve emitted polarization.  ``'isotropic'`` is not supported for
  RIXS and is rejected with a warning.
* **Broadening** is a Lorentzian half width at half maximum.  ``gamma_c`` is the
  inverse core-hole lifetime (it dominates XAS and the incident-energy axis of
  RIXS); ``gamma_f`` is the final-state or resolution width on the RIXS
  energy-loss axis. ``gamma_c`` may be a scalar or an array with the same
  shape as ``ominc``; ``gamma_f`` may be a scalar or an array with the same
  shape as ``eloss``.
* **Temperature** (in K) sets Boltzmann weights over the retained low-energy
  initial states, so ``num_evals`` in ``ed`` must be large enough to cover all
  thermally populated states.
* Returned array shapes: ``xas`` has shape ``(len(ominc), len(pol_type))``;
  ``rixs`` has shape ``(len(ominc), len(eloss), len(pol_type))``.

The widths enter directly as :math:`\gamma`, without a factor of one half.
For example, an XAS line at excitation energy :math:`\Delta E` has the form

.. math::

   L(\omega-\Delta E;\gamma_c)
   = \frac{1}{\pi}\frac{\gamma_c}
     {(\omega-\Delta E)^2+\gamma_c^2}.

Its full width at half maximum is :math:`2\gamma_c`. The RIXS intermediate
resolvent contains :math:`\omega_{in}+E_i-H_n+i\gamma_c`, and its energy-loss
lines use the same Lorentzian with :math:`\gamma_f` (full width
:math:`2\gamma_f`).
