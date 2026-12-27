Performance changes
===================

These changes make the program faster or reduce its memory. Except for P10, they do not change the
method or the random numbers, and the CCS stayed the same up to rounding. The optional cutoff of item
P4 is an approximation and is off by default.

The times were measured with 16 threads, unless stated otherwise. Each gain is relative to the version
just before that change, so the gains cannot be multiplied together.

.. list-table::
   :header-rows: 1
   :widths: 8 50 42

   * - Item
     - Change
     - Measured effect
   * - P1
     - No memory allocation inside the potential
     - He 5 to 14 % faster
   * - P2
     - In N\ :sub:`2`, the terms of the center of the molecule are calculated once per atom, not 6
       times
     - N\ :sub:`2` about 4 times faster
   * - P3
     - The ion stays fixed, and each trajectory carries a 3×3 rotation matrix
     - Included in P4
   * - P4
     - Vectorized loops, and an optional cutoff with an octree
     - Exact sum 1.2 to 2.1 times faster. With the cutoff, 32 774 atoms: 3 times faster in He and
       about 11 times in N\ :sub:`2`
   * - P5
     - He loop vectorized with any compiler flags; arrays aligned to 64 bytes
     - Without ``-ffast-math``, ubiquitin in He: 15.6 s → 4.8 s. With the default flags, up to 7 %
   * - P6
     - The gas is chosen at compile time (templates); LTO is optional
     - No measurable gain (below 1 %)
   * - P8
     - The ``b2max`` search starts at the edge of the molecule and runs in parallel
     - 32 774 atoms: 6 to 12 times faster. Acetaminophen: 1.1 times
   * - P10
     - Random numbers calculated from the index of the trajectory (Philox4x32-10)
     - 2.4 million trajectories: 183 MB → 26 MB. Time unchanged

Item P7, a faster search for the start position, was studied and not implemented, because that search
takes about 1 % or less of the evaluations of the potential. Item P9, parallelism over conformations
and on GPUs, has not been done.

Change of the random numbers (P10)
----------------------------------

The program used the Mersenne Twister and now uses Philox. The sequence of random numbers is different,
so the CCS is not identical to the one of earlier versions, even with the same input. In the
comparisons, the differences were within 2 combined statistical errors:

.. list-table::
   :header-rows: 1
   :widths: 34 22 22 22

   * - Case
     - Mersenne Twister
     - Philox
     - Difference / error
   * - Acetaminophen, He
     - 70.65 Å\ :sup:`2`
     - 70.91 Å\ :sup:`2`
     - 0.8
   * - Acetaminophen, N\ :sub:`2`
     - 132.33 Å\ :sup:`2`
     - 133.41 Å\ :sup:`2`
     - 0.5
   * - Melittin, N\ :sub:`2`
     - 843.71 Å\ :sup:`2`
     - 858.42 Å\ :sup:`2`
     - 0.5
   * - Ubiquitin, He
     - 1 053.02 Å\ :sup:`2`
     - 1 049.69 Å\ :sup:`2`
     - −0.3

Build system
------------

CMake replaced the three makefiles. There is no path to edit any more, and the CCS is the same as with
the old build. See :doc:`installation`.
