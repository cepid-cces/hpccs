Method
======

HPCCS follows the trajectory method of MOBCAL (``MOBIL2``).

#. **Input.** The ion is read and centered at its center of mass.
#. **Largest impact parameter.** For each velocity, the program finds the largest impact parameter
   *b* that still deflects the gas (1 − cos χ ≥ 0.0005, where χ is the scattering angle). The code
   stores its square, ``b2max``.
#. **Trajectories.** The gas is launched at the ion with an impact parameter up to this limit and a
   random orientation of the ion. The equations of motion are integrated with a Runge-Kutta-Gill
   start and an Adams-Moulton predictor-corrector.
#. **Average.** The CCS is the average of (1 − cos χ) over velocities, impact parameters and
   orientations, multiplied by the area that was sampled. The mobility comes from the CCS, with the
   second-order correction.

A trajectory is valid when its total energy at the end is within 1 % of the energy at the start.

Potential
---------

The interaction between the gas and the ion has two parts:

- a Lennard-Jones term for each atom:
  :math:`4\varepsilon\left[(\sigma/r)^{12} - (\sigma/r)^{6}\right]`;
- the ion-induced dipole term: the charges of the ion polarize the gas, which gives an energy
  proportional to the square of the electric field at the position of the gas.

In nitrogen, the partial charges of N\ :sub:`2` also interact with the charges of the ion. The
Lennard-Jones terms are then calculated for the two nitrogen atoms.

.. _n2-model:

Nitrogen models
---------------

The program does not follow the rotation of N\ :sub:`2`. At each position it calculates the
potential with the molecule aligned along x, y and z (:math:`V_1, V_2, V_3`) and combines the three
with Boltzmann weights:

.. math::

   w_i = \frac{e^{-V_i/kT}}{\sum_j e^{-V_j/kT}}, \qquad
   \mathbf{F} = -\sum_i w_i \nabla V_i

The force is the same expression in all models. Field 8 of ``config.in`` chooses the potential and
the value of kT:

.. list-table::
   :header-rows: 1
   :widths: 12 58 30

   * - Field 8
     - Potential
     - Temperature in kT
   * - 0 (default)
     - :math:`V = \sum_i w_i V_i` (MOBCAL)
     - 500 K
   * - 1
     - :math:`V = -kT \ln\left[\frac{1}{3}\sum_i e^{-V_i/kT}\right]`
     - 500 K
   * - 2
     - the same as 1
     - temperature of field 6

In model 0 the force is not the exact gradient of the potential, because the weights also depend on
the position. In models 1 and 2 it is, so the model itself conserves energy.

Model 1 gave the same CCS as model 0 in the tests, because the force that moves the gas is the same.
Model 2 changes the force through kT. At 298 K it changed the CCS by +3.8 % in acetaminophen, −1.1 %
in melittin and −0.13 % in ubiquitin.

Model 0 remains the default because the N\ :sub:`2` parameters were fitted with it.
