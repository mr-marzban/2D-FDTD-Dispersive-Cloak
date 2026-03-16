# 2D-FDTD-Dispersive-Cloak

A 2D finite-difference time-domain (FDTD) simulator for dispersive electromagnetic cloak devices, featuring UPML absorbing boundaries and TF/SF oblique plane-wave injection.

---

## Overview

This repository implements a full 2D FDTD simulation of a cylindrical electromagnetic cloak based on the Drude dispersive material model.  The simulator reproduces the results of:

> W. Yang, L. Liu, Y. Huang,
> *"The FDTD simulation for the performance of dispersive cloak devices,"*
> **Applied Mathematics Letters**, 88 (2019) 171–178.
> [https://doi.org/10.1016/j.aml.2018.08.020](https://doi.org/10.1016/j.aml.2018.08.020)

The code is written entirely in **MATLAB** and is organized into reusable functions under `src/`.

---

## Features

- **Dispersive cloak material** — Radially-graded Drude model (plasma frequency varies with position inside the cloak annulus)
- **UPML absorbing boundary** — Uniaxial PML with geometric conductivity grading (Gedney 1996)
- **TF/SF oblique injection** — Gaussian-modulated cosine plane wave at arbitrary incidence angle via an auxiliary 1-D FDTD
- **Ideal & non-magnetic cloak modes** — Switch material parameters to compare perfect and non-magnetic cloak responses
- **Quantitative cloak metric** — Scattering energy intensity δ = Ê_s / Ê_t (Poynting-vector based, Eq. 2.10)
- **Live visualisation** — `pcolor` snapshots of E_z at configurable intervals

---

## Background

Electromagnetic cloaking, first proposed by Pendry et al. and Leonhardt (2006) using transformation optics, redirects incident waves around a hidden object so that no scattering is visible in the far field.  Real cloak materials are dispersive: their electromagnetic parameters vary with frequency.  This simulation studies how the effective operating bandwidth and incidence angle affect the quality of cloaking using the FDTD method — the first time-domain quantitative study of dispersive cloak materials.

**Cloak geometry:**
A cylindrical shell with inner radius R₁ and outer radius R₂ surrounds a perfectly-conducting core.  The shell permittivity and permeability follow the ideal transformation-optics prescriptions (Eq. 2.4 of the paper), implemented via a Drude dispersion relation so that time-domain FDTD can handle the frequency dependence.

---

## Installation

### Requirements

- MATLAB R2018b or later (no additional toolboxes required)

### Clone

```bash
git clone https://github.com/RezaMarzban/2D-FDTD-Dispersive-Cloak.git
cd 2D-FDTD-Dispersive-Cloak
```

---

## Usage

### Quick Start

Open MATLAB, navigate to the repository root, and run:

```matlab
fdtd_cloak_main
```

The simulation will display live snapshots of the E_z field every `vis_step` half-steps.

### Configuring Parameters

All physical and numerical parameters are collected at the top of [fdtd_cloak_main.m](fdtd_cloak_main.m) under the `%% PARAMETERS` section.  The most commonly changed values are:

| Parameter | Default | Description |
|-----------|---------|-------------|
| `frequency` | `3e9` | Centre frequency of the Gaussian pulse [Hz] |
| `length_AIR` / `width_AIR` | `400` | Problem-space grid size [cells] |
| `R1` | `0.04` | Inner cloak radius [m] |
| `R2` | `0.08` | Outer cloak radius [m] |
| `PML_layers` | `16` | Absorbing PML thickness [cells] |
| `dx`, `dy` | `λ/100` | Spatial step [m] |
| `dt` | `1.67e-12` | Time step [s] |
| `TimeDuration` | `1200` | Total time steps |
| `t0` | `50` | Gaussian pulse time offset [steps] |
| `plasmonicFrequency` | `1e10` | Drude plasma frequency [rad/s] |
| `full_width_at_tenth_of_maximum` | `1e9` | Gaussian bandwidth [Hz] |
| `TFSFBndryOffset` | `0.08` | TF/SF offset from UPML boundary (fraction) |
| `phiAngle` | `45` | Incident wave angle [deg] (paper convention) |
| `vis_step` | `15` | Visualisation interval [half-steps] |

---

## Project Structure

```
2D-FDTD-Dispersive-Cloak/
├── fdtd_cloak_main.m              ← Entry point: set parameters & run
├── projectFDTD.m                  ← Original monolithic implementation
├── src/                           ← Modular MATLAB functions
│   ├── compute_tfsf_indices.m     ← TF/SF boundary index calculation
│   ├── select_tfsf_corner.m       ← First-struck corner selection
│   ├── compute_cloak_coefficients.m ← Drude dispersive FDTD coefficients
│   ├── compute_upml_params.m      ← UPML stretching / conductivity matrices
│   ├── update_Bx.m                ← Bx field update (curl of E + TF/SF)
│   ├── update_By.m                ← By field update (curl of E + TF/SF)
│   ├── update_Hx.m                ← Hx field update (dispersive / UPML)
│   ├── update_Hy.m                ← Hy field update (dispersive / UPML)
│   ├── update_Hinc.m              ← Auxiliary 1-D H incident update + ABC
│   ├── update_Dz.m                ← Dz field update (curl of H + TF/SF)
│   ├── update_Ez.m                ← Ez field update (Drude / UPML)
│   ├── update_Einc.m              ← Auxiliary 1-D E incident update + source
│   └── plot_Ez_field.m            ← Live E_z snapshot visualisation
├── Images/                        ← Simulation output screenshots
│   ├── 1.png  …  5.png
├── README.md
├── LICENSE
└── .gitignore
```

---

## Simulation Results

### Material parameter distributions

The radially-graded relative permeability (μ_r) and azimuthal permeability (μ_φ) inside the cloak annulus:

![Cloak material parameters](Images/2.png)

*Left: μ_r distribution. Right: μ_φ distribution.  Inside the inner radius the fields are zero (perfect conductor).*

---

### Free-space plane wave (no cloak)

Oblique Gaussian wave propagating through the grid without a cloak object present — used for normalisation of the scattering energy intensity δ:

![Free-space propagation](Images/1.png)

*E_z snapshots showing undisturbed Gaussian wave propagation at two time instants.*

---

### Cloaking effect — φ = 90°, Δf = 1 GHz

E_z field at step ~1079 with the cloak active (left) vs the reference field (right).  The wave bends smoothly around the concealed cylinder with minimal scattering:

![Cloaking at 90 deg](Images/3.png)

---

### Cloaking effect — φ = 45°, Δf = 1 GHz

Oblique incidence showing wave re-emergence behind the cloak with well-preserved wavefronts:

![Cloaking at 45 deg oblique](Images/4.png)

---

### Non-magnetic cloak comparison

At step ~764, contrasting perfect cloak (left) and non-magnetic cloak (right).  The non-magnetic case exhibits visible reflection due to impedance mismatch:

![Non-magnetic cloak comparison](Images/5.png)

---

## Methodology

### Algorithm

1. **Initialise** material coefficient matrices (Drude cloak + UPML)
2. **Pre-compute** FDTD update coefficients (`compute_cloak_coefficients`, `compute_upml_params`)
3. **Time loop:**
   - Advance B fields (`update_Bx`, `update_By`) with TF/SF corrections
   - Advance H fields (`update_Hx`, `update_Hy`) — dispersive in cloak, standard elsewhere
   - Advance auxiliary 1-D H (`update_Hinc`) with absorbing BC
   - Advance D field (`update_Dz`) with TF/SF corrections
   - Advance E field (`update_Ez`) — Drude in cloak, UPML elsewhere
   - Inject next incident sample (`update_Einc`)
4. **Visualise** E_z snapshots at chosen intervals

### Key equations

- Faraday / Ampere in UPML split form (Eqs. 2.1–2.2)
- Dispersive H update coefficients A, B, F (Eq. 2.3 and surrounding definitions)
- Ideal cloak material parameters μ_r, μ_φ, ε_z (Eq. 2.4)
- Gaussian excitation (Eq. 2.6)
- Scattering energy intensity δ = Ê_s / Ê_t (Eqs. 2.7–2.10)

---

## Reference

If you use this code please cite the original paper:

```bibtex
@article{yang2019fdtd,
  title   = {The FDTD simulation for the performance of dispersive cloak devices},
  author  = {Yang, Wei and Liu, Lele and Huang, Yunqing},
  journal = {Applied Mathematics Letters},
  volume  = {88},
  pages   = {171--178},
  year    = {2019},
  doi     = {10.1016/j.aml.2018.08.020}
}
```

---

## Contact

- **Author:** Reza Marzban
- **GitHub:** [@RezaMarzban](https://github.com/RezaMarzban)

---

## License

This project is licensed under the MIT License — see the [LICENSE](LICENSE) file for details.
