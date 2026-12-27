Cutoff for large molecules
==========================

By default, each evaluation of the potential sums every term over every atom. For large molecules,
field 9 of ``config.in`` turns on an approximation: atoms near the gas are still summed exactly,
and distant groups of atoms are replaced by a few equivalent particles.

.. code-block:: text

   1  10  20  500  1000  298.0  2  0  12

When to use it
--------------

.. list-table::
   :header-rows: 1
   :widths: 60 40

   * - Case
     - Recommendation
   * - Small molecules, or helium with up to a few thousand atoms
     - No cutoff: the exact sum is faster
   * - N\ :sub:`2` with more than about 1 000 atoms
     - 12 Å
   * - Tens of thousands of atoms, He or N\ :sub:`2`
     - 12 Å
   * - Reference results, or comparison with MOBCAL
     - No cutoff

The minimum is 2 × the largest σ of the molecule + 0.1 Å (+ 0.55 Å in N\ :sub:`2`), usually 7 to
8 Å. A radius above 12 Å reduces the error little and makes the calculation slower.

For a new kind of molecule, run once with and once without the cutoff, with ``itn`` of at least 4,
and compare.

Measured accuracy and time
--------------------------

Cutoff of 12 Å against the exact sum, same random numbers, 16 threads:

.. list-table::
   :header-rows: 1
   :widths: 30 16 18 16 20

   * - Case
     - Trajectories
     - CCS difference
     - Statistical error
     - Time, exact → cutoff
   * - Ubiquitin (1 235 atoms), He
     - 60 000
     - +0.02 %
     - 0.75 %
     - 27 s → 43 s
   * - Ubiquitin, N\ :sub:`2`
     - 2 000
     - +0.9 %
     - 2.2 %
     - 22 s → 15 s
   * - 4AVT (32 774 atoms), He
     - 256
     - +0.4 %
     - 4 %
     - 85 s → 28 s
   * - 4AVT, N\ :sub:`2`
     - 256
     - −1.6 %
     - 5 to 8 %
     - 277 s → 25 s

The differences are within the statistical error. With 256 trajectories that error is large, so
the 4AVT rows show no evidence of a bias but do not exclude one of a few percent. The error in the
potential is about 10\ :sup:`-4` to 10\ :sup:`-3` kT in He and 10\ :sup:`-3` kT in N\ :sub:`2`.

How it works
------------

The molecule is divided once into an octree, with up to 16 atoms per leaf. Each internal cube
receives 14 pseudo-particles that reproduce the charge and the dispersion coefficient
c\ :sub:`6` = 4εσ\ :sup:`6` of its atoms up to the quadrupole.

For each position of the gas, the tree is traversed from the root:

- a cube close to the gas is opened, so every atom closer than the cutoff is summed exactly;
- a distant cube is replaced by its pseudo-particles;
- in between, both forms are calculated and mixed with a smooth weight.

The derivative of the weight is included in the force. The force therefore remains the exact
gradient of the approximate potential, and the trajectories conserve energy (in N\ :sub:`2`, with
model 1 or 2; see :ref:`n2-model`).

In N\ :sub:`2`, the terms of the two nitrogen sites are exact within the cutoff and pass, over the
last 2 Å, to an expansion in s/r, where s = 0.55 Å is the distance of the site from the center.
