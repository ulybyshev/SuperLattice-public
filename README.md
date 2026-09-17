# Computational Routines for Strongly Correlated Quantum Systems

This repository provides a collection of computational routines implementing various algorithms, primarily for strongly correlated quantum systems. Its main goal is to provide a unified framework where different routines  accept a general second-quantized quantum Hamiltonian in the same input format. This format is also closely aligned with the one used in Wannier90 code to describe the band structure. This design enables quick data transfer between, e.g. DFT and Quantum Monte Carlo (QMC), as well as a seamless switch between different computational routines within the package. In addition, input files can be (at least partially) generated using the Graphical User Interface provided in the [`./GUI`](./GUI) folder.

## Features

### 1. General Solver for Two-Fermionic Hamiltonians

* Computes spectrum, wavefunctions and lattice dispersion (when translational symmetry is present).
* Computes thermal averages of arbitrary observables via automatic Wick decomposition and simplification of expressions written in terms of fermionic creation and annihilation operators.
* Provides exact real-frequency spectral functions for any two-particle correlator (e.g. for linear response theory).

### 2. Projection onto a Specific Band

* Supports general Hamiltonians combining two-fermionic kinetic part with four-fermionic interaction.
* Takes into account both intra-band and virtual inter-band processes (see [arXiv:2312.01491](https://arxiv.org/abs/2312.01491) for the details).
* Produces an effective Hamiltonian for the selected band, which can be solved (for small clusters) using internal exact diagonalization routine.

### 3. General Auxiliary-Field Quantum Monte Carlo 

* Handles general quantum Hamiltonians combining two-fermionic and four-fermionic terms (see documentation for detailed expressions).
* Works for systems without translational or spin symmetry; when spin symmetry is present, it is automatically detected and exploited to speed up calculations.
* Computes thermal averages of any observable expressed in terms of creation–annihilation operators, employing automatic simplification and Wick decomposition of such expressions.
* Supports computation of Euclidean-time–displaced correlators of these observables.


### 4. Analytical Continuation

* Performs statistical analytical continuation from Euclidean-time correlators to real-frequency spectral functions.

---

## Documentation

Further documentation for the QMC part is available in the [`./docs`](./docs) folder.
`superlattice -h` command is accessible after running the configuration script (see below) and provides a quick overview of command-line options. 
Folder [`./examples/example_lattice `](./examples/example_lattice ) contains example tight-binding and QMC calculation for the simple case of Hubbard model on square lattice away of half filling but at high enough temperature to escape the sign problem. Observables include D-wave structure factor, charge-charge and spin-spin Euclidean time correlators and current-current correlator, defined both via the input file and using the algebra of fermionic creation-annihilation operators. See documentation for further details. 

## Third-party libraries

The code needs BLAS, LAPACK, [GNU GSL](https://www.gnu.org/software/gsl/) and multithreaded [SuperLU](https://github.com/xiaoyeli/superlu_mt) libraries. For conveninence, archives with appropriate versions of those libraries are added in the [`./lib`](./lib) folder, and compilation of the libraries is added in `configure.sh` script. For optional hdf5 output, one needs serial hdf5 library with installed h5c++ compiler. HDF5 library is not included in the repository and should be installed separately. Enabling of hdf5 output is done via command line option `-hdf5` of `configure.sh` script (see below). 


## Installation

1. Display help for the configuration script:

   ```
   source configure.sh -h
   ```

   This shows all available options.

   For a first-time installation, run the configuration script with the `-c` option to compile libraries, and either `-l` or `-u` depending on whether you want to use the included BLAS and LAPACK libraries or a user-provided BLAS/LAPACK.

   **Important:** Default arguments are set for macOS with Apple Silicon. For Linux systems, update compiler names (see the description of options of `configure.sh` file) and add the option:

   ```
   -s LINUX
   ```

2. Clean previous builds (if any):

   ```
   make clean
   ```

3. Build all components:

   ```
   make all
   ```

---

### Comments

* The C/C++ compiler must support the **C++20** standard.
* The BLAS and LAPACK included in the repository are only reference ones. 
  For better performance (e.g., on HPC systems), provide a link to an optimized BLAS and LAPACK implementations using the `-u` option of `configure.sh`. It is always possible to unset the BLAS/LAPACK link by running  `configure.sh` with empty `-u "" ` option. 

#### Example: Linking an optimized BLAS

If the BLAS/LAPACK link contains multiple libraries separated by spaces, wrap the entire list in quotes:

```
-u "-blas_link1 -lapack_link2"
```

A typical option for the Intel MKL library would be:

```
-u "-Wl,--no-as-needed -lmkl_intel_lp64 -lmkl_sequential -lmkl_core -lm -ldl"
```

Note that the **sequential** version of BLAS should be used, since OpenMP parallelization is managed by the code itself and by the SuperLU library.

## License

This software is licensed under the **GNU Lesser General Public License v3.0 (LGPL-3.0)**.
You may redistribute and/or modify it under the terms of the license as published by the Free Software Foundation.

See the [LICENSE](./LICENSE) file for the full text of the license.

## Authors
See [AUTHORS.md](./AUTHORS.md) for a full list of contributors.