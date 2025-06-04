# 🧩 ipad
- **Incheon Package for Ab-initio real-time Dynamics**(ipad) is a software package for performing real-time time-dependent density functional theory (RT-TDDFT) calculations depending on Quantum Espresso.

---

## 📝 Overview

- `ipad` is a scientific software package designed to perform real-time dynamics.
- It supports **RT-TD-DFT (real-time time-dependent density functional theory)** simulations.  
- It is built for high-performance and scalability, with a focus on **modular design**, **extensibility**, and **research reproducibility**.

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
│   ├── I_BASE/       # Base files for ipad program. mpi, io, and basic modules
│   ├── I_MOD/        # Modules for ipad program.
│   ├── E_BASE/       # Base files based on Quantum Espresso.
│   ├── E_MOD/        # Modules based on Quantum Espresso.
│   ├── ipad/         # main routine modules
│   └── Postproc/     # Postprocessing modules
├── bin/          # Executable files
├── build/        # Build directory
├── test/         # Unit and regression tests
├── docs/         # Documentation (in progress)
├── example/      # Example input/output files
└── README.md     # Project overview
```

---

## ⚙️ Installation
```bash
cd ${YOUR_QE_DIR}
git clone https://github.com/ComputationalCondensed-matterPhysicsLab/ipad.git
cd ipad
make
make install
```
### 📦 Submodules
```bash
git submodule update --init
git submodule update --init $(submodule_name)
```

---

## 🛠️ Dependencies
- **Quantum Espresso** and it's build environment
### 🧰 Optional
- **Python** (for post-processing)
  - **fortdepend** (install with `pip install fortdepend`)
