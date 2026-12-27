Known limitations
=================

Parameters and model
--------------------

- **Elements without Lennard-Jones parameters.** Only H, C, N, O, F, Na, Si, P, S and Fe have values.
  Ions and metals such as Cl, K, Ca, Mg and Zn interact only through their charge. In a test with
  ubiquitin and 6 such ions, 2.5 % of the trajectories were excluded in He, and in N\ :sub:`2` the
  program stopped because 11.9 % failed.
- **Phosphorus in helium** uses the values of silicon. This is a convention, not a fit.
- **Nitrogen.** The rotation of N\ :sub:`2` is represented by 3 fixed orientations, and its
  polarizability is isotropic. No comparison with experimental CCS has been made to choose between
  models 0, 1 and 2.

Calculation
-----------

- **One conformation per run.** Only the first model of a PQR file is calculated.
- **Fixed random numbers.** Independent replicas with the same input are not possible, because the key
  of the generator is fixed in the code.
- **Standard deviation.** The value reported is the deviation between cycles, not the error of the
  mean.
- **Search of b2max.** Its trajectories are not repeated when they fail the energy test. For all
  velocities but the first, the stopping test can use deflections calculated for the previous velocity,
  as in MOBCAL.
- **Working directory.** The program must run from the root of the repository, or from a directory that
  has a copy of ``config/``.

Validation
----------

The corrections were tested by comparing versions and with cases built to trigger each error. These
tests show that the errors were fixed. They are not a statistical validation of the CCS: before you
publish results, use production parameters and compare with reference or experimental values.
