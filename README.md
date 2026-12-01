# Unisolv

**Unisolv** is a fast, self-contained C11/OpenMP continuum solvation solver for computing solvation free energies ($\Delta G_{\text{solv}}$) of neutral organic molecules, ions, polypeptides, and transition-metal complexes.

Built for high-throughput conformational ensembles and large molecular systems, **Unisolv** eliminates external linear-algebra dependencies and external charge-conversion wrappers while keeping memory consumption under **10 MB RAM**.

---

## Key Highlights

- **Zero External Dependencies:** Pure C11 + OpenMP implementation (`-lm` only). No `LAPACK`, `BLAS`, Fortran runtime, or Python environment required.
- **Constant Low Memory Footprint:** Solves surface polarization iteratively/directly without allocating giant $N_{\text{grid}} \times N_{\text{grid}}$ dense matrices, preventing out-of-memory crashes on large peptides (e.g., Ala₁₉) and dense Lebedev/Fibonacci grids.
- **Smooth Sphere-Junction Regularization:** Eliminates numerical instabilities and singularities when surface grid points from neighboring atomic spheres approach one another.
- **Exact Built-in Charge Model 5 (`CM5` / `CM5M`):** Converts 5th-column Hirshfeld atomic charges (from ORCA, Gaussian, xTB, etc.) into CM5 charges in memory for elements **$Z = 1\dots 118$**, matching the reference Fortran `CM5PAC` (May 2015) implementation to 10⁻⁶ e.
- **Trajectory & Ensemble Ready:** Processes both single geometries and multi-frame `.xyz` trajectories (from `Uniconf`, `CREST`, or MD) in a single pass with OpenMP multi-threading.
- **Self-Locating Parameter Tables:** Automatically searches for `solv.txt`, `radii_el.txt`, and `radii_disp.txt` first in the current working directory (`./`) and then in the directory containing the `unisolv` executable.

---

## Physical Model & Methodology

### 1. Solvation Free Energy Decomposition
The total free energy of transfer from the gas phase to solution ($\Delta G_{\text{solv}}$, in **kcal/mol**) is partitioned into electrostatic and non-electrostatic contributions:

$$\Delta G_{\text{solv}} = \Delta G_{\text{el}} + \Delta G_{\text{cav}} + \Delta G_{\text{disp}}$$

- **Electrostatic Polarization ($\Delta G_{\text{el}}$):** Computed via apparent surface charges distributed over the solvent-accessible surface (SAS) constructed from element-specific electrostatic radii (`radii_el.txt`) and the solvent probe radius (`solv.txt`), scaled by the dielectric factor $f(\varepsilon) = (\varepsilon - 1) / (\varepsilon + k)$.
- **Cavitation & Dispersion ($\Delta G_{\text{cav}} + \Delta G_{\text{disp}}$):** Evaluated from exposed atomic surface areas using solvent surface tension / cavitation descriptors (`solv.txt`) and atomic dispersion parameters (`radii_disp.txt`).

### 2. Built-in Hirshfeld → CM5 Charge Conversion (`--cm5`)
When invoked with `--cm5`, **Unisolv** converts input Hirshfeld population charges $q_k^{\text{Hirsh}}$ into CM5 charges $q_k^{\text{CM5}}$ using the Marenich–Cramer–Truhlar bond-order dipole-preserving scheme:

$$q_k^{\text{CM5}} = q_k^{\text{Hirsh}} + \sum_{k' \neq k} T_{kk'} \, B_{kk'}$$

where the Pauling-type bond order $B_{kk'} = \exp\big[-\alpha (r_{kk'} - R_k - R_{k'})\big]$ uses Pyykkö–Atsumi single-bond covalent radii ($R_k$) and $\alpha = 2.474\text{ \AA}^{-1}$, and $T_{kk'} = D_k - D_{k'}$ (with pairwise parameters $D_{kk'}$ for H–C, H–N, H–O, C–N, C–O, N–O).
- Covers the entire periodic table **$Z = 1\dots 118$** (including transition metals, lanthanides, and actinides).
- Optional `--cm5m` flag enables the coordination-number-dependent Ag–Ag correction term for silver clusters.

---

## Quick Start

Run the precompiled static Linux binary directly from the cloned repository:

    chmod +x unisolv-linux-x86_64
    ./unisolv-linux-x86_64 input_hirshfeld.xyz water 300 100 --cm5

---

## Compilation

### 1. Local Optimized Build (Recommended for your machine)
```bash
gcc -O3 -march=native -std=c11 -fopenmp main.c params.c solv_calc.c cm5.c -lm -o unisolv
```

### 2. Portable Static Binary (Runs on any 64-bit Linux distribution)
*(Omits `-march=native` so the binary runs cleanly across diverse x86_64 CPUs without `Illegal instruction` errors.)*
```bash
gcc -O3 -std=c11 -static -fopenmp main.c params.c solv_calc.c cm5.c -lm -o unisolv-linux-x86_64
strip unisolv-linux-x86_64
```

---

## Input File Format

**Unisolv** accepts standard `.xyz` files (single-frame or concatenated multi-frame trajectories) with atomic partial charges in the **5th column** (in elementary charge units, e):

```text
3
Water molecule with Hirshfeld charges (a.u.)
O    0.000000    0.000000    0.117300   -0.254100
H    0.000000    0.757200   -0.469200    0.127050
H    0.000000   -0.757200   -0.469200    0.127050
```

- **5th column = Hirshfeld charges:** Run with `--cm5` to convert to CM5 charges on the fly.
- **5th column = CM5 / CHELPG / RESP charges:** Run without `--cm5`.
- **No 5th column:** **Unisolv** prints a warning and evaluates only non-electrostatic terms ($\Delta G_{\text{el}} = 0$).

---

## Command-Line Usage & Options

```bash
./unisolv <input.xyz> <solvent> <n_grid_heavy> <n_grid_H> [n_threads] [options]
```

### Positional Arguments

| Argument | Type | Description |
| :--- | :--- | :--- |
| `<input.xyz>` | `path` | Path to single-structure or multi-conformer `.xyz` file. |
| `<solvent>` | `string` | Case-insensitive solvent identifier matching `solv.txt` (e.g., `water`, `toluene`, `thf`, `acetonitrile`, `dmso`, `chloroform`, `methanol`, `octanol`). |
| `<n_grid_heavy>` | `int` | Surface grid points per heavy atom ($Z > 1$). Recommended: `200`–`300`. |
| `<n_grid_H>` | `int` | Surface grid points per hydrogen atom ($Z = 1$). Recommended: `80`–`100`. |
| `[n_threads]` | `int` | *(Optional)* Number of OpenMP threads. Defaults to `OMP_NUM_THREADS` or all available CPU cores. |

### Optional Flags

| Flag | Description |
| :--- | :--- |
| `--cm5` / `-cm5` | Convert 5th-column **Hirshfeld** charges to **CM5** charges ($Z = 1\dots 118$) prior to solvation calculation. |
| `--cm5m` / `-cm5m` | Enable **CM5M** parameterization (adds coordination-number-dependent $\text{Ag–Ag}$ term). |
| `--print-cm5` | Print the converted CM5 / CM5M atomic charges to `stdout` for verification or export. |

---

## Usage Examples

### 1. Standard Solvation Calculation from Hirshfeld Charges
```bash
./unisolv solute_hirshfeld.xyz water 300 100 --cm5
```

### 2. Verify Converted CM5 Charges on a Transition-Metal Complex
```bash
./unisolv ru_catalyst_hirsh.xyz toluene 300 100 --cm5 --print-cm5
```

### 3. Using Pre-Computed CM5 or CHELPG Charges (No Conversion)
```bash
./unisolv ligand_cm5.xyz dmso 250 80
```

### 4. High-Throughput Multi-Conformer Ensemble on 16 OpenMP Threads
```bash
./unisolv conformers_hirsh.xyz acetonitrile 250 80 16 --cm5 > solvation_results.txt
```

---

## Parameter Files

Keep all six parameter tables either in your working directory or in the same folder as the `unisolv` binary:

- **`solv.txt`**: Solvent database containing solvent name, bulk dielectric constant ($\varepsilon$), solvent probe radius ($\text{\AA}$), and surface tension / cavitation-dispersion coefficients.
- **`radii_el.txt`**: Element-specific atomic radii ($\text{\AA}$) used to build the electrostatic cavity.
- **`radii_disp.txt`**: Element-specific dispersion parameters.
- **`radii_cav.txt` & `radii_cav_main.txt`**: Atomic cavitation radii tables.
- **`ki.txt`**: Element-specific scaling parameters.

---

## Output Description

For each frame in `<input.xyz>`, **Unisolv** outputs the energy components in **kcal/mol**:
- `G_el` — Electrostatic polarization free energy ($\Delta G_{\text{el}}$)
- `G_cav` / `G_disp` — Non-electrostatic cavitation and dispersion contributions
- `G_solv` — Total solvation free energy ($\Delta G_{\text{solv}}$)

---

## References

If you use **Unisolv** in published work, please cite:

1. **Solv: An Alternative Continuum Model Implementation Based on Fixed Atomic Charges, Scaled Particle Theory, and the Atom–Atom Potential Method** Y. Minenkov  *J. Chem. Theor. Comput. 2023, 19, 5221 – 5230 (DOI: 10.1021/acs.jctc.3c00410)*.
2. **Charge Model 5 (CM5):** A. V. Marenich, S. V. Jerome, C. J. Cramer, D. G. Truhlar, *"Charge Model 5: An Extension of Hirshfeld Population Analysis for the Accurate Description of Molecular Interactions in Gaseous and Condensed Phases"*, *J. Chem. Theory Comput.* **2012**, *8* (2), 527–541. DOI: `10.1021/ct200866d`.
3. Vyboishchikov, S. F.; Voityuk, A. A. **Fast Non-Iterative Calculation of Solvation Energies for Water and Non-Aqueous Solvents.** *J. Comput. Chem.* **2021**, *42*, 1184−1194.
