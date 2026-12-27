Installation
============

Requirements
------------

- CMake 3.16 or newer
- A C++11 compiler with OpenMP: GCC, Clang or Intel oneAPI (``icpx``)
- Linux or macOS. The code uses ``posix_memalign``, which native Windows does not have.

GCC 7.2, 13 and 15 and Intel icpx 2025.2 have been tested.

Building
--------

.. code-block:: console

   $ git clone -b robustness https://github.com/cepid-cces/hpccs.git
   $ cd hpccs
   $ cmake -B build
   $ cmake --build build -j

The executable is ``build/hpccs``. This documentation describes the ``robustness`` branch, which has
the corrections and the CMake build. The ``master`` branch does not have them yet.

For Intel oneAPI, load the environment before configuring:

.. code-block:: console

   $ source /opt/intel/oneapi/setvars.sh
   $ CXX=icpx cmake -B build
   $ cmake --build build -j

``setvars.sh`` is needed only to build. The path of the OpenMP library is stored in the
executable.

Build options
-------------

Pass them to ``cmake -B build``.

.. list-table::
   :header-rows: 1
   :widths: 30 12 58

   * - Option
     - Default
     - Effect
   * - ``-DHPCCS_NATIVE=OFF``
     - ``ON``
     - Portable binary, without ``-march=native`` (``-xHost`` for Intel). Use it when the program
       is built on one machine and runs on another.
   * - ``-DHPCCS_FAST_MATH=OFF``
     - ``ON``
     - Removes ``-ffast-math`` (``-fp-model fast``) and keeps ``-fno-math-errno``.
   * - ``-DHPCCS_LTO=ON``
     - ``OFF``
     - Link-time optimization. The measured gain was below 1 %, and it changes the rounding.

If you replace the compiler flags, keep at least ``-fno-math-errno``. Without it the N\ :sub:`2`
potential is about 3 times slower.

Prefer a GCC newer than your CPU. An older GCC does not recognize the CPU in ``-march=native``
and tunes the code for another one: on an i7-11700K, GCC 7.2 is about 50 % slower in N\ :sub:`2`
than GCC 13 or 15.
