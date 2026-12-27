Input files
===========

PQR file
--------

A PQR file has one line per atom, with the fields separated by spaces or tabs:

.. code-block:: text

   ATOM  1  N  MET  A  1  27.340  24.430  2.614  0.1592  1.8240

The order is: record, serial number, atom name, residue name, chain (optional), residue number,
insertion code (optional), ``x y z`` in Å, charge and radius. The last five fields are read from
the end of the line, so files with and without a chain letter both work.

- ``ATOM`` and ``HETATM`` records are read. That includes water, if it is in the file: the program
  shows how many ``HETATM`` atoms are water. Remove them if you do not want them in the ion.
- If the file has several models, only the first is used, and a warning is printed.
- The radius must be present but is not used.
- If two numbers are glued together (``-100.123-200.456``), the program stops and shows the line.
  Generate the file again with the ``--whitespace`` option of PDB2PQR.

`PDB2PQR <https://pdb2pqr.readthedocs.io>`_ and the
`H++ server <http://biophysics.cs.vt.edu/>`_ produce PQR files from PDB structures.

.. _elements:

How the element is identified
-----------------------------

A PQR file has no element column, so the element comes from the names of the atom and of the
residue. The first rule that applies is used:

#. Mixed case written explicitly: ``Na``, ``Cl``, ``Fe``, ``Na+``.
#. Atom name equal to the residue name: ``NA NA``, ``CL CL``, ``CA CA`` are ions.
#. In ``HETATM`` records, names that start with CL, BR, FE, ZN, MG, MN, CU or SE.
#. Otherwise, the first letter: ``CA`` is a carbon, ``HG1`` a hydrogen, ``OD1`` an oxygen.

The program prints the count of each element. If an atom is misread, write its name in mixed case,
for example ``Cd`` for cadmium.

Lennard-Jones parameters
------------------------

The parameters are in ``config/AtomsMLJHe.csv`` (helium) and ``config/AtomsMLJN2.csv`` (nitrogen).
Each line has four fields separated by spaces or tabs: element, mass (u), ε (J) and σ (m).

.. warning::

   Only H, C, N, O, F, Na, Si, P, S and Fe have Lennard-Jones parameters in these tables. The other
   elements, among them Cl, K, Ca, Mg, Mn, Zn, Cu, Br and I, have ε = σ = 0.

   An atom of these elements interacts with the gas only through its charge, without the
   short-range repulsion. The program prints a warning when the molecule has one. Trajectories
   that come close to it may not conserve energy; if more than 5 % of them fail, the
   calculation stops.

To use such an element, enter its ε and σ in the table of the gas. They must be consistent with
the other values of the table.
