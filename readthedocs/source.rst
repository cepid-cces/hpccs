Source code
===========

Each source file starts with a comment that describes its role and, where there are any, the
corrections made in it. The item numbers are the ones of :doc:`corrections` and :doc:`performance`.

Flow of a calculation
---------------------

.. code-block:: text

   main (hpccs.cpp)
   ├── fcoordinates (fhandler.cpp)      config.in, table of the gas, PQR file
   ├── constants of the gas             m1, dipol, mconst, mu
   └── mobil2 (mobil2.cpp)
       ├── rotate, frameFromAngles      orientation along x
       ├── setupPotentialData           atom arrays and, with a cutoff, the octree
       ├── b2max search                 gsangHe / gsangN2, orientation along x
       ├── Monte Carlo integration      gsangHe / gsangN2, random orientation
       │   └── diffeq → deriv → dljpotHe / dljpotN2
       └── averages                     CCS, mobility, standard deviation

Files
-----

.. list-table::
   :header-rows: 1
   :widths: 26 50 24

   * - File in ``src/``
     - Role
     - Items
   * - ``hpccs.cpp``
     - Main program, constants of the gas, output
     - 1.1, 1.3, 1.4, 1.7
   * - ``fhandler.cpp``
     - Reads and validates ``config.in``, the tables and the PQR file
     - 1.5, 1.6, 1.7, 1.11
   * - ``mobil2.cpp``
     - ``b2max`` search, Monte Carlo integration, averages
     - 1.3, 1.4, 1.8, 1.10, P8, P10
   * - ``gsang.cpp``
     - One trajectory: start position, integration, angle, energy test
     - 1.2, 1.3, 1.4, P3, P8
   * - ``diffeq_deriv.cpp``
     - Integrator and equations of motion
     - P3, P6
   * - ``potentialHe.cpp``
     - Potential and gradient in He
     - P1, P3, P4, P5
   * - ``potentialN2.cpp``
     - Potential and gradient in N\ :sub:`2`; the 3 orientations
     - 1.9, P2, P3, P4
   * - ``molframe.cpp``
     - Rotation matrices, atom arrays, octree
     - P3, P4, P5
   * - ``rotate.cpp``
     - Initial orientation along x
     - P3
   * - ``globals.cpp``
     - Global variables, documented in ``headers/globals.hpp``
     -
   * - ``molecule.cpp``, ``atomMLJ.cpp``
     - Data of the atoms and of the parameter table
     -

``headers/philox.hpp`` has the random number generator (P10), and ``headers/constants.hpp`` the
numerical constants, such as the thresholds of item 1.3. ``src/mt.cc``, the old Mersenne Twister, is no
longer compiled.

Return codes of mobil2()
------------------------

.. list-table::
   :header-rows: 1
   :widths: 10 90

   * - Code
     - Meaning
   * - 0
     - Success
   * - 1
     - The search or the refinement of ``b2max`` did not converge
   * - 2
     - The orientation along x failed
   * - 3
     - More than 5 % of the trajectories were excluded
   * - 4
     - The cutoff is smaller than the minimum
   * - 5
     - No trajectory was deflected

In all cases other than 0, ``main`` prints an error, does not write ``output.out`` and exits with code
1.

Building this documentation
---------------------------

.. code-block:: console

   $ cd readthedocs
   $ pip install -r requirements.txt
   $ sphinx-build -W -b html . _build/html

Open ``_build/html/index.html`` in a browser. Read the Docs uses the same files, through
``.readthedocs.yaml`` in the root of the repository.
