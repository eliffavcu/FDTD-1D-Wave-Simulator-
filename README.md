# 1D FDTD Electromagnetic Wave Simulator

A high-fidelity 1D electromagnetic wave solver implementing the **Finite-Difference Time-Domain (FDTD)** method using the **Yee Lattice** and **Leapfrog Algorithm**.

## 🚀 Overview

This simulator models the propagation of electromagnetic waves in various physical scenarios. It is designed to demonstrate fundamental wave phenomena such as reflection, transmission, and absorption.

### Key Features:
- **Numerical Method:** 1D Yee Lattice with staggered spatial and temporal grids.
- **Boundary Conditions:**
  - **Periodic:** Perfect ring-style periodicity for continuous wave cycles.
  - **Hard:** Dirichlet boundaries (PEC - Perfect Electric Conductor).
  - **Open/Absorbing:** 1st-order Mur Absorbing Boundary Condition (ABC) for minimal reflection.
- **Material Support:** Support for spatially varying dielectric regions (modeling refractive index changes).
- **Initial Conditions:** Flexible initialization including sinusoidal steady-state and Gaussian pulses.

## 🧠 Theory

The solver discretizes Maxwell's curl equations in 1D:
- $\frac{\partial H}{\partial t} = -\frac{1}{\mu} \frac{\partial E}{\partial z}$
- $\frac{\partial E}{\partial t} = -\frac{1}{\epsilon} \frac{\partial H}{\partial z}$

Using normalized units ($c=1$), the updates follow the leapfrog scheme, ensuring second-order accuracy in both space and time.

## 🛠️ Usage

To run the predefined experiments and generate results:

```bash
python run_experiments.py
```

### Requirements:
- Python 3.x
- NumPy
- Matplotlib (for visualization)

## 📂 Project Structure

- `fdtd_solver.py`: Core engine implementing the Yee lattice updates and boundary logic.
- `run_experiments.py`: Script to execute different physical scenarios (periodic, dielectric, absorbing).
- `config.py`: Simulation parameters (grid size, time steps, Courant number).
- `figures/`: Visual outputs demonstrating wave behavior in different scenarios.

---
*Project by Elif Avcu*
