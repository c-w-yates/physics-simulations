# Central-Force Orbital Dynamics & Integrator Study

Object-oriented 2D central-force simulator in Python comparing first-order explicit Euler integration against second-order symplectic Drift–Kick–Drift (DKD) Leapfrog integration.

## Problem & Method

- Callable force classes (`InverseSquare` and `HookeForce`) expose both `__call__(x, t)` and `.potential(x)`, decoupling the force law from the integrator.
- Integrator comparison: Propagates $\mathbf{x}_0 = (1.5, 2.0)$, $\mathbf{v}_0 = (0.4, 0.0)$ in an attractive inverse-square field ($A = -1.0$, $\Delta t = 0.04$) over $t \in [0, 50]$ (~4 orbits), tracking trajectories, total energy $T + V$, and angular momentum $L_z$.
- Equal-energy ensemble: Launches 12 bodies from $\mathbf{x}_0$ with identical speed $v_0 = 0.4$ across angles $[-65^\circ, +25^\circ]$ using DKD Leapfrog ($\Delta t = 0.01$, $t \in [0, 26]$).

## Results

![Euler vs Leapfrog diagnostics](figures/integrator_comparison.png)

![Equal-energy Keplerian refocusing animation](figures/equal_energy_ensemble.gif)

## Notes

- Explicit Euler steadily gains energy and spirals outward, whereas DKD Leapfrog keeps the total energy error bounded around the starting value over all four orbits.
- Each Leapfrog kick evaluates a purely radial force at the midpoint position ($\mathbf{x}_{n+1/2} \times \mathbf{f} = 0$), preserving $L_z$ up to floating-point round-off.
- Since all 12 orbits start at $r_0 = 2.5$ with speed $v_0 = 0.4$, they share $E = 0.08 - 0.40 = -0.32$, semi-major axis $a = A/(2E) = 25/16$, and period $T = 2\pi\sqrt{m a^3 / |A|} \approx 12.27$, refocusing at $\mathbf{x}_0$ after each orbit.
