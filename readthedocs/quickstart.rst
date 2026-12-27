Quick start
===========

This example calculates the CCS of ubiquitin (1235 atoms, charge +4) in helium. The PQR file is in
the repository.

1. Set the parameters
---------------------

Put this line in ``config/config.in``, with the fields separated by tabs or spaces:

.. code-block:: text

   1  10  20  50  1000  298.0  1

It asks for 10 cycles × 20 velocities × 50 points = 10 000 trajectories at 298 K in helium (gas 1).
That is enough for a quick test; for production, use 500 points or more. :doc:`configuration`
describes every field.

2. Run
------

Run from the root of the repository, because the program reads ``config/`` with a relative path:

.. code-block:: console

   $ ./build/hpccs pqr_files/04_1ubq_carga_4_min.pqr

To choose the number of threads, set ``OMP_NUM_THREADS``. It does not change the result.

3. Check what was read
----------------------

.. code-block:: text

   Parameters (config/config.in): conformations = 1, itn = 10, inp = 20, imp = 50, ipr = 1000, temperature = 298 K, gas = 1
   PQR file: 1235 atoms read (1235 ATOM, 0 HETATM), total charge = 4
   Elements: C 378 H 633 N 105 O 118 S 1
   Potential: exact sum over every atom

Confirm the number of atoms, the total charge and the elements before you use the result.

4. Read the result
------------------

.. code-block:: text

   Average (second order) TM mobility = 	5.206223e-05
   Inverse average (second order) # TM mobility = 	1.920778e+04
   Average TM cross section = 1.029684e+03
   Standard deviation (percent) = 3.728145
   Total number of Trajectories 10000
   Number of lost trajectories  = 0	 = 0.00%

The CCS is 1030 Å\ :sup:`2`. The deviation between the 10 cycles is 3.7 %, so the statistical
error of the mean is about 1.2 % (3.7 % divided by √10). The last digits may differ on your
machine, because the compiler and the CPU change the rounding.

The same values are written to ``output.out`` in the current directory, which each run overwrites.
:doc:`output` explains every line.
