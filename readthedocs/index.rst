HPCCS
=====

HPCCS (High Performance Collision Cross Section) calculates the collision cross section (CCS)
and the mobility of an ion in helium or nitrogen. It uses the trajectory method of MOBCAL,
parallelized with OpenMP and vectorized.

The input is a PQR file (coordinates and charges of the ion) and one line of parameters. The
output is the CCS in Å\ :sup:`2`, the mobility, and counters that show whether the calculation
can be trusted.

.. code-block:: console

   $ cmake -B build
   $ cmake --build build -j
   $ ./build/hpccs molecule.pqr

If you have results from an earlier version, read :doc:`corrections` first: some of the errors
fixed there changed the CCS or the mobility without any warning.

.. toctree::
   :maxdepth: 1
   :caption: Using HPCCS

   installation
   quickstart
   configuration
   input
   output
   cutoff

.. toctree::
   :maxdepth: 1
   :caption: Method and changes

   method
   corrections
   performance
   limitations

.. toctree::
   :maxdepth: 1
   :caption: Development

   source

.. toctree::
   :maxdepth: 1
   :caption: About

   citation
