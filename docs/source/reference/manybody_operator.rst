manybody_operator
=================

To migrate an existing occupation-vector basis to
:func:`~edrixs.solvers.build_op`, encode each row in its original order.
For example, given a one-body coefficient matrix ``emat`` and occupation
vectors ``rows``::

    states = [sum(int(n) << i for i, n in enumerate(row)) for row in rows]
    basis = edrixs.FockBasis(states, norbs=emat.shape[0])
    matrix = edrixs.build_op(emat, None, basis, backend='dense')()

For a two-body operator, pass ``None, umat`` as the first two arguments.
For transitions, convert the left and right bases separately and pass them in
that order. To retain a custom coefficient cutoff, pass
``backend_kws={'tol': tol}`` to :func:`~edrixs.solvers.build_op`.

.. automodule:: edrixs.manybody_operator
   :members:
