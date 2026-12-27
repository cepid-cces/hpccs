Output and messages
===================

The results are printed on the screen and written to ``output.out`` in the current directory. The
file also records the parameters used. It is overwritten by each run and is not written when the
calculation fails.

Results
-------

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - Line
     - Meaning
   * - ``Average (second order) TM mobility``
     - Mobility with the second-order correction.
   * - ``Average TM cross section``
     - CCS in Å\ :sup:`2`.
   * - ``Standard deviation (percent)``
     - Standard deviation of the CCS **between cycles**. To estimate the statistical error of the
       mean, divide it by √\ ``itn``.

Trajectory counters
-------------------

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - Line
     - Meaning
   * - ``Number of lost trajectories``
     - Excluded because they did not conserve energy, even with a smaller time step. Expect 0 or
       close to it. Above 1 % there is a warning; above 5 % the program stops.
   * - ``Number of trajectories not started``
     - Passed far from the molecule and counted with no deflection. Values above 0 are normal in
       elongated ions with little charge.
   * - ``Number of trajectories at step limit``
     - The gas was still near the molecule after about 30 000 steps. They count with an angle of
       π/2, a convention of MOBCAL. If there are many, the CCS depends on that convention.
   * - ``Number of trajectories repeated with smaller time step``
     - Failed the energy test at first and were repeated. The ones that passed are in the average.

Error messages
--------------

When there is an error, the program exits with code 1 and no result.

.. list-table::
   :header-rows: 1
   :widths: 45 55

   * - Message
     - What to do
   * - ``cannot open config/config.in``
     - Run from the root of the repository.
   * - ``cannot open PQR file``
     - Check the path given on the command line. The message is also printed when no file is
       given.
   * - ``invalid PQR record at line N``
     - Correct the line shown. See :doc:`input`.
   * - ``atom(s) with an element not found``
     - Rename the atoms or add the element to the table. See :ref:`elements`.
   * - ``trajectories ... did not conserve energy``
     - More than 5 % of the trajectories failed. The usual cause is a charged atom without
       Lennard-Jones parameters; look for the warning at the start of the run.
   * - ``no trajectory was deflected by the ion``
     - The ion has no charge and no Lennard-Jones parameters, so it does not interact with the
       gas. Check the charges and the elements.
   * - ``b2max search did not converge`` or ``b2max refinement did not converge``
     - The gas is still deflected very far from the ion. Check the coordinates and the total
       charge.
   * - ``L-J cutoff ... is too small``
     - Use at least the value shown, or 0 for the exact sum. See :doc:`cutoff`.

Reproducibility
---------------

The random numbers have a fixed key, so the same input gives the same result, with any number of
threads. Another compiler, other flags or another CPU can change the rounding. Trajectories with
several collisions are chaotic, so a rounding difference can change a few of them. Compare
versions or machines with enough trajectories, and judge the difference against the statistical
error.
