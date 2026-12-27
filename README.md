# HPCCS – High Performance Collision Cross Section Calculation

HPCCS calculates the collision cross section (CCS) and the mobility of ions in helium or nitrogen with the trajectory method.

**Contents:** [Citation](#citation) | [License](#license) | [Compiling](#compiling) | [Configuration](#configuration) | [Running](#running) | [Making the PQR file](#making-the-pqr-file) | [Documentation](#documentation) | [Contact](#contact)

---

## Citation

> Zanotto, L., Heerdt, G., Souza, P. C. T., Araujo, G. & Skaf, M. S. High Performance Collision Cross Section Calculation - HPCCS. *Journal of Computational Chemistry*, 2018, DOI: [10.1002/jcc.25199](https://doi.org/10.1002/jcc.25199).

---

## License

This program is licensed granted by STATE UNIVERSITY OF CAMPINAS – UNICAMP (the “University”) for use of HIGH PERFORMANCE COLLISION CROSS SECTION - HPCCS (“the Software”) through this website https://github.com/cepid-cces/hpccs (the ”Website”). By downloading the Software through the Website, you (the “Licensee”) are confirming that you agree that your use of the Software is subject to the academic license terms.

The full terms are in the [license](license) file.

---

## Compiling

### Requirements

- CMake 3.16 or newer
- A compiler with OpenMP: GCC, Clang or Intel. Tested with GCC 7.2, 13 and 15 and Intel icpx 2025.2.

### GCC or Clang (default)

In the repository root, run:

```bash
cmake -B build
cmake --build build -j
```

The executable is `build/hpccs`.

### Intel oneAPI

```bash
source /opt/intel/oneapi/setvars.sh
CXX=icpx cmake -B build
cmake --build build -j
```

`setvars.sh` is needed only to build: the path of `libiomp5.so` is stored in the executable. The classic `icpc`, removed from oneAPI in 2024, is also accepted.

### Build options

Pass them to `cmake -B build`, for example:

```bash
cmake -B build -DHPCCS_NATIVE=OFF
```

| Option | Default | Effect |
|---|---|---|
| `-DHPCCS_LTO=ON` | `OFF` | Link-time optimization (`-flto` in GCC, `-ipo` in Intel). It gave no measurable gain in our tests (< 1 %) and changes the rounding. |
| `-DHPCCS_NATIVE=OFF` | `ON` | Portable binary, without `-march=native` / `-xHost`. |
| `-DHPCCS_FAST_MATH=OFF` | `ON` | Removes `-ffast-math` / `-fp-model fast` (keeps `-fno-math-errno`). |

### Compiler flags

The default build (Release) uses:

| Compiler | Flags |
|---|---|
| GCC / Clang | `-O3 -ffast-math -march=native` |
| Intel | `-O2 -fp-model fast -xHost` |

If you change the flags, keep at least `-fno-math-errno`: without it the N₂ potential is about 3 times slower (each `sqrt` has to keep `errno`). The He potential is vectorized with or without these flags.

### Choosing the GCC version

- **The old advice to use GCC 7.2 no longer applies.** The arrays are now 64-byte aligned by the code itself (`posix_memalign`), whatever the compiler.
- **Prefer a GCC newer than your CPU.** An older GCC does not recognize it in `-march=native` and tunes for another one. On an i7-11700K, GCC 7.2 picks `knl` and is about 50 % slower in N₂ than GCC 13 or 15.
- **512-bit vectors.** On the same CPU, GCC 7.2 is about 7 % faster in He, only because it uses 512-bit vectors. A recent GCC also does it with the option below, at the cost of N₂ becoming about 35 % slower:

  ```bash
  cmake -B build -DCMAKE_CXX_FLAGS=-mprefer-vector-width=512
  ```

---

## Configuration

All parameters must be in one single line of `config/config.in`, separated by tabs (spaces also work):

```text
1	10	20	500	1000	298.0	2
```

| Field | Parameter | Type | Default | Description |
|:---:|---|---|---|---|
| 1 | Conformations | integer | 1 | Number of conformations (generally 1). Only the first conformation (model) of the PQR file is calculated; a warning is printed if this value is > 1. |
| 2 | `itn` | integer | 10 | Number of complete cycles for the average mobility calculation in MOBIL2. |
| 3 | `inp` | integer | 20 | Number of points in the velocity integration in MOBIL2. |
| 4 | `imp` | integer | 500 | Number of points in the Monte Carlo integrations of impact parameter and orientation in MOBIL2. |
| 5 | `ipr` | integer | 1000 | Number of rotations in the average potential calculation. Read but not used by the current version. |
| 6 | Temperature | number | required | Temperature in K. It must be > 0. |
| 7 | Gas | integer | required | `1` for helium, `2` for nitrogen. Any other value is an error. |
| 8 | N₂ model | integer | 0 | Optional, only used with gas 2. See [Nitrogen model](#nitrogen-model-field-8). |
| 9 | L-J cutoff | number | 0 | Optional, in Å. `0` is the exact sum over every atom. See [L-J cutoff](#l-j-cutoff-field-9). |

### Rules

- Fields 1 to 4 receive the default value if they are < 1, and field 5 if it is negative.
- Blank lines and lines starting with `#` are ignored. If there is more than one parameter line, only the first one is used (a warning is printed).
- The program stops with an error message if `config/config.in` is missing, has no parameter line, or has a field that is not a number.
- The values actually used, and the fields that received a default value, are printed at the start of the run. The parameters are also written to `output.out`.

### Nitrogen model (field 8)

How the potential of the 3 N₂ orientations is combined:

| Value | Potential | kT |
|:---:|---|---|
| `0` (default) | MOBCAL: Boltzmann-weighted average of the 3 orientations | 500 K |
| `1` | Consistent potential, `-kT ln[(1/3) sum exp(-V/kT)]` | 500 K |
| `2` | Same as `1` | k × temperature (field 6) |

In model 1 the force is the same as in model 0 and is the exact gradient of the potential, so the energy is conserved by the model. Any other value is an error.

### L-J cutoff (field 9)

With a value > 0 the potential uses an octree. The atoms near the gas (every atom closer than the cutoff) are summed exactly, and distant groups of atoms are replaced by multipoles (charge and dispersion up to the quadrupole). The blending is smooth, so the force stays the exact gradient of the potential.

- **When to use it:** only for large molecules (tens of thousands of atoms; in N₂ also from about a thousand atoms). For small molecules the exact sum is faster.
- **Value:** 12 is a good value. The minimum is 2 × the largest sigma (+ 0.55 Å in N₂) + 0.1 Å; a smaller or negative value is an error.
- **Error in the potential with 12 Å:** about 1e-4 to 1e-3 kT in He and 1e-3 kT in N₂.

Field 8 must also be written, even in helium:

```text
1	10	20	500	1000	298.0	1	0	12
```

---

## Running

From the repository root, enter:

```bash
./build/hpccs filename.pqr
```

The results are printed on the screen and written to `output.out`.

> **Note:** run the program from the repository root, because it reads the `config/` folder from the current directory.

---

## Making the PQR file

- **[PDB2PQR](http://pdb2pqr.sourceforge.net/)** is a Python software package that converts protein files in PDB format to PQR format.
- **[H++](http://biophysics.cs.vt.edu/)** is a server that, given a (PDB) structure file, outputs the completed structure in several common formats (PDB, PQR, AMBER inpcrd/prmtop) and provides a set of tools for the analysis of electrostatic-related molecular properties.

---

## Documentation

The [readthedocs/](readthedocs/index.rst) folder has the full documentation: method, meaning of the output, [corrections](readthedocs/corrections.rst) and [known limitations](readthedocs/limitations.rst).

---

## Contact

For more information about HPCCS please contact:

- Munir Skaf: skaf@iqm.unicamp.br
- Leandro Zanotto: leandro.zanotto@gmail.com
