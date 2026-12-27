Corrections
===========

This page lists the errors that were fixed, what each one did to the results, and which earlier
results are affected. The item numbers are the ones used in the comments of the source code.

Which earlier results should be recalculated
--------------------------------------------

.. list-table::
   :header-rows: 1
   :widths: 48 40 12

   * - If the earlier calculation had
     - The result was
     - Item
   * - Nitrogen as the gas
     - Wrong mobility; CCS little affected
     - 1.1
   * - A PQR file with a chain letter or an insertion code
     - Wrong CCS
     - 1.5
   * - Ligands, ions or cofactors in ``HETATM`` records
     - Calculated without them
     - 1.5
   * - Several models in one PQR file
     - Models superimposed as one molecule
     - 1.5
   * - Ions or metals such as Na, Cl, Zn, Fe or Ca
     - Calculated with the parameters of another element
     - 1.6
   * - An elongated ion with little or no charge
     - CCS possibly too small
     - 1.2
   * - An ion lying exactly on the x axis
     - Meaningless CCS
     - 1.10
   * - More than one parameter line in ``config.in``
     - Calculated with the last line, not the first
     - 1.7
   * - Phosphorus, in helium
     - Calculated without the Lennard-Jones term of P
     - 1.11

For a globular protein without ions, read correctly from the PQR file, the corrections to the
trajectories did not change the CCS in the tests. Any result still differs from earlier versions by
statistical noise, because the random numbers changed (item P10 in :doc:`performance`).

Physics and numerics
--------------------

Item 1.1: gas constants set before the gas was read
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

*Error.* The mass and the polarizability of the gas were chosen before ``config.in`` was read, so the
program always used the values of helium. In nitrogen, the mobility was calculated with a mass of
4.0026 u instead of 28.0134 u.

*Correction.* The configuration is read first. A gas other than 1 or 2 is an error.

Item 1.2: start position of the trajectories
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

*Error.* To choose where a trajectory starts, the program needs the extent of the molecule along the
direction of flight. In the Monte Carlo integration this extent was fixed at 0. If the potential was
already weak at the center, the trajectory was given up and counted as not deflected, even if there
were atoms farther along the path.

*Correction.* The extent is calculated for each orientation. In a neutral rod of 30 carbon atoms, the
CCS increased by 21 % in He and 2.7 % in N\ :sub:`2`. In ubiquitin it did not change.

Item 1.3: trajectories that do not conserve energy
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

*Error.* These trajectories were counted, but their angles still entered the average.

*Correction.* A trajectory that fails is repeated with the same impact parameter and orientation, with
1/2 and then 1/4 of the time step. If it still fails, it is excluded and the average is taken over
the valid ones. Above 1 % of exclusions there is a warning; above 5 % the program stops.

Item 1.4: trajectories at the step limit
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

*Error.* A trajectory that reached the limit of about 30 000 steps received an angle of π/2, with no
energy test and no report. Failures of the ``b2max`` search were also added to the counter of lost
trajectories.

*Correction.* The angle π/2 is accepted only if energy is conserved. These trajectories have their own
counter, and the counter of lost trajectories covers only the Monte Carlo integration.

Item 1.8: write past the end of a table
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

*Error.* The ``b2max`` search wrote one position past the end of a table of 2 500 values when it did
not converge. This happened only if the gas was still deflected at b ≈ 152 Å.

*Correction.* The table grows with the size of the molecule, and the index is checked before each
write.

Item 1.9: force and potential in nitrogen
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

*Error.* In the N\ :sub:`2` model of MOBCAL, the force is not the exact gradient of the potential, and
the Boltzmann weights use 500 K at any temperature.

*Correction.* Two consistent models are available in field 8 of ``config.in``. The default is still the
model of MOBCAL, so results do not change unless you choose another. See :ref:`n2-model`.

Item 1.10: molecule aligned with the x axis
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

*Error.* If the atom farthest from the center of mass was exactly on the x axis, the orientation
divided 0 by 0. The program did not detect it and reported a CCS without meaning: 3.7 Å\ :sup:`2` for
a rod of 30 carbon atoms in He.

*Correction.* This case is handled, and the check of the orientation now detects invalid numbers. The
same rod now gives about 366 Å\ :sup:`2` (320 000 trajectories).

Ions with zero charge
~~~~~~~~~~~~~~~~~~~~~

*Error.* If the potential was too weak at every start position, the ``b2max`` search never ended. It
printed the same message without stopping, and the output could reach gigabytes in less than a
minute. This happened in very small ions without charge, such as a single neutral atom.

*Correction.* The trajectory is counted as not deflected and the search goes on. If no trajectory of
the whole calculation is deflected, the program stops with an error instead of reporting a CCS of 0.

Limit in the refinement of b2max
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

*Error.* The second stage of the ``b2max`` search had no limit. No case in which it failed to end is
known.

*Correction.* It stops with an error at the same limit as the first stage. Results do not change.

Input
-----

Item 1.5: reading the PQR file
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

*Error.* The chain was read as a number. With a chain letter, the reading failed and the atom kept the
coordinates and the charge of the previous line. Ubiquitin with a chain letter gave 176 Å\ :sup:`2`
instead of 1 047 Å\ :sup:`2`, with no warning. ``HETATM`` records were ignored, and all the models of
a file were superimposed.

*Correction.* The numeric fields are read from the end of the line and validated. ``HETATM`` records are
read, only the first model is used, and an invalid line stops the program.

Item 1.6: identification of the element
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

*Error.* Names in upper case were reduced to the first letter, so ``NA`` became nitrogen, ``CL`` carbon
and ``FE`` fluorine. An atom that was not in the table received undefined mass and parameters.

*Correction.* The element is identified by the rules in :ref:`elements`. An element that is not in the
table is an error, and the program prints the composition of the molecule.

Item 1.7: values of config.in
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

*Error.* The documented defaults did not exist. Missing or zero fields caused divisions by zero or
made the program hang. If the file had more than one line, the last one was used.

*Correction.* Every field is validated, the defaults are applied, and the first parameter line is used.
The values used are printed and written to ``output.out``.

Item 1.11: elements without Lennard-Jones parameters
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

*Error.* Several elements have ε = σ = 0 in the tables, so they do not repel the gas at short range.

*Correction, partial.* Phosphorus in helium received the values of silicon (ε = 1.35 meV, σ = 3.5 Å),
the convention MOBCAL uses for S and Fe. The other elements still have no parameters, and the program
prints a warning when the molecule has one of them. See :doc:`limitations`.
