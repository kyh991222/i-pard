# ipad
* **Incheon Package of Ab-initio real-time Dynamics**  
* A modular and efficient software package for real-time time-dependent density functional theory (RT-TDDFT) calculations depends on Quantum Espresso.

---

## 📦 Overview

`i_pad` is a scientific software package designed to perform real-time dynamics.
It supports **RT-TD-DFT (real-time time-dependent density functional theory)** simulations.  
It is built for high-performance and scalability, with a focus on **modular design**, **extensibility**, and **research reproducibility**.

---

## 🚀 Features

✔️ Clean, readable, and maintainable codebase  
✔️ Various Time-Integration Schemes  
✔️ Various Linear Solvers  
✔️ Plane-Wave basis sets
✔️ Dependence on Quantum Espresso
✔️ Support for MPI parallelization

---

## 📂 Folder Structure

```bash
i_pad/
├── src/          # Source code
│   ├── TD_BASE/        # mpi, io, and basic modules
│   ├── TD_MOD/         # additional modules to be used in TDDFT
│   ├── TD_PW/          # PWscf in Quantum Espresso for TDDFT
│   ├── RT_TDDFT/       # main routine modules
│   └── Postprocess/    # Postprocessing modules
├── bin/          # Executable files
├── build/        # Build directory
├── test/         # Unit and regression tests
├── docs/         # Documentation (in progress)
├── example/      # Example input/output files
└── README.md     # Project overview
```

## ⚙️ Installation
```bash
cd ${YOUR_QE_DIR}
git clone https://github.com/ComputationalCondensed-matterPhysicsLab/ipad.git
cd ipad
make
```

## 🛠️ Dependencies
- **Quantum Espresso**: A suite of open-source computer codes for electronic-structure calculations and materials modeling at the nanoscale.
- cmake >= 3.10
- make
- ifort
- gcc