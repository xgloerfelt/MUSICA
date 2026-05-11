# MUSICA Solver

MUltiscale Solver In Computational Aerodynamics:
High-performance Fortran code for Computational Fluid Dynamics
(simplified version for IDRIS HACKATHON)

## ✨ Features

* High-order Finite Difference solver for compressible Navier-Stokes equations
* Parallelized with MPI for distributed-memory systems
* Modular Fortran structure

---

## ⚙️ Requirements

* MPI implementation (e.g. OpenMPI or Intel MPI)
* Fortran compiler (tested with `gfortran`, `nvfort` and Intel compilers)
* Unix-like environment

---

## 🔧 Compilation

Using MPI wrapper compiler:

* NVIDIA fortran:
```bash
mpifort -O3 -tp=native -Ktrap=fp -r8 -w
```
* GNU fortran:
```bash
mpifort -O3 -mavx -ffpe-trap=invalid,zero,overflow -fdefault-real-8 -w
```
* INTERL fortran:
```bash
mpiifort -O3 -xAVX -fpe0 -r8 -w -diag-disable=10448
```

### Notes

* You may need:

  * `-fdefault-real-8` if using implicit double precision
* Debug mode:
* NVIDIA fortran:
```bash
mpifort -O0 -g -Mbounds -Mchkptr -Ktrap=inv,divz,ovf -traceback -r8
```
* INTEL fortran:
```bash
mpiifort -O0 -r8 -g -traceback -C -fpe0 -warn all,noexternal,nounused -debug all -check all -check noarg_temp_created -diag-disable=10448
```

---

## ▶️ Running

```bash
mpirun -n 4 ./musicaa
```

* Adjust `-n` to match available cores
* Input parameters are defined in run directory (see below)

---

## 📁 Project Structure

```
.
├── src/              # Fortran source files
├── tests/            # Simulation results
├── LICENSE
├── README.md
```

---

## 🧠 Numerical Method

The code computes flow fields using:

* high-order Finite Difference for spatial derivatives
* explicit Runge-Kutta algorithm for time advancement
* fitering solution to add necessary numerical dissipation
* Boundary conditions: periodic,wall,non-reflecting,turbomachinery

Typical workflow:

1. 
2. 
3. 
4. 

## ⚠️ Important Notes

* Arrays used in MPI routines (e.g. subarray datatypes) must be of type `INTEGER`
* Ensure consistency between MPI implementation and compiler
* Avoid mixing different MPI libraries at runtime

---

## 📊 Output

Outputs may include:

* 
* 
* 

Format: plain text / binary (depending on configuration)

---

## 📚 Citation

If you use this code in academic work, please cite:

```
Author Name, "MUSICA", 2026.
```

(You can also add a `CITATION.cff` file for automatic GitHub citation support.)

---

## 📜 License

This project is licensed under the MIT License – see the LICENSE file for details.

---

## 🤝 Contributing

Contributions are welcome:

* Bug fixes
* Performance improvements
* Documentation

Please open an issue or submit a pull request.

---

## 📬 Contact

For questions or collaboration:

* GitHub issues preferred
* or contact: [your.email@example.com](mailto:your.email@example.com)

---

## 🚀 Future Work

* GPU acceleration
* Better I/O and visualization tools

---
