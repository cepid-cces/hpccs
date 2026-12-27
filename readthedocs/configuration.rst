Configuration (config.in)
=========================

The parameters are one line of ``config/config.in``, with the fields separated by tabs or spaces.
Blank lines and lines that start with ``#`` are ignored. If there is more than one parameter line,
only the first is used, and the program prints a warning.

.. code-block:: text

   # conf  itn  inp  imp  ipr   T(K)   gas  [N2 model]  [cutoff]
   1       10   20   500  1000  298.0  2

.. list-table::
   :header-rows: 1
   :widths: 8 20 14 58

   * - Field
     - Name
     - Default
     - Meaning
   * - 1
     - conformations
     - 1
     - Number of conformations. Only the first model of the PQR file is calculated; a larger
       value prints a warning.
   * - 2
     - ``itn``
     - 10
     - Number of complete cycles. The standard deviation is calculated between cycles.
   * - 3
     - ``inp``
     - 20
     - Number of points in the velocity integration.
   * - 4
     - ``imp``
     - 500
     - Number of Monte Carlo points (impact parameter and orientation) per velocity.
   * - 5
     - ``ipr``
     - 1000
     - Read and validated, but not used by the current version.
   * - 6
     - temperature
     - none
     - Temperature in K. It must be greater than 0.
   * - 7
     - gas
     - none
     - ``1`` for helium, ``2`` for nitrogen.
   * - 8
     - N2 model
     - 0
     - Optional. How the orientations of N\ :sub:`2` are combined: ``0``, ``1`` or ``2``. See
       :ref:`n2-model`.
   * - 9
     - cutoff
     - 0
     - Optional. Cutoff in Å for large molecules; ``0`` is the exact sum. See :doc:`cutoff`.

The number of trajectories is ``itn`` × ``inp`` × ``imp``.

Rules
-----

- Fields 1 to 4 take the default when they are smaller than 1, and field 5 when it is negative.
  The program lists the fields that received a default.
- The temperature and the gas must always be written.
- Fields 1 to 5, 7 and 8 must be integers. A value such as ``10abc`` is an error.
- To use field 9 you must also write field 8, even in helium, where it has no effect:

  .. code-block:: text

     1  10  20  500  1000  298.0  1  0  12
