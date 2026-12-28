# Physics Simulations

Selected numerical physics simulations written in Python (`NumPy`, `Matplotlib`), originally developed as extended projects for Part IB Physics (*Introduction to Computing*, Cavendish Laboratory, University of Cambridge).

## Projects

| Project | Method | Key Physics |
| :--- | :--- | :--- |
| [`central-force-orbits/`](central-force-orbits/) | Explicit Euler vs. symplectic Drift–Kick–Drift Leapfrog | Energy drift, exact angular-momentum conservation, and Keplerian period degeneracy |
| [`1d-hard-spheres/`](1d-hard-spheres/) | Event-driven collision scheduling with inverse masses | Elastic impulses, machine-precision KE conservation, and discrete 3:1 mass-ratio billiard orbits |

## Preview

### Central-Force Orbital Dynamics & Integrator Study
![Euler vs Leapfrog integrator comparison](central-force-orbits/figures/integrator_comparison.png)

### 1D Elastic Hard-Sphere Simulation
![1D hard-sphere diagnostics and relative KE drift](1d-hard-spheres/figures/collision_diagnostics.png)

## Quick Start

```bash
pip install numpy matplotlib pillow
python central-force-orbits/orbits.py
python 1d-hard-spheres/hard_spheres.py
```