# 🧩 ipard
- **Incheon Package for Ab-initio Real-time Dynamics**(ipard) is a software package for performing real-time time-dependent density functional theory (RT-TDDFT) calculations depending on Quantum Espresso.

---

## ⚙️ Installation
1. move to your Quantum Espresso source directory
```bash
cd ${YOUR_QE_DIR}
```
2. clone i-meow and this repository
```bash
git clone https://github.com/I-CCPL/i-meow.git
git clone https://github.com/I-CCPL/i-pard.git
```
3. edit flags in `i-meow/setting.mk` and `i-pard/mods.mk`
4. build i-meow and i-pard
```bash
cd i-pard
make
```

---

## 🛠️ Dependencies
#### `Quantum Espresso`
- current version is compatible with QE-7.3.1
- download at [Quantum Espresso official website](https://www.quantum-espresso.org/) or [github](https://github.com/QEF/q-e) or [gitlab](https://gitlab.com/QEF/q-e)
#### `makedepf90`
- (Optional) Fortran dependency generator
- install with
```bash
conda install -c conda-forge makedepf90
```
