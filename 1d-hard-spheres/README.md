# 1D Elastic Hard-Sphere Simulation

Event-driven 1D elastic collision engine in Python verifying kinetic energy conservation and exploring phase-space structure across equal- and unequal-mass systems.

## Method

- Inverse-mass impulse formulation: Every `Particle` stores $w_i = 1/m_i$, unifying particle–particle collisions and immovable walls ($w = 0$) using a single equation without $\infty/\infty$ singularities:
  $$v_1 = u_1 - w_1 \frac{2(u_1 - u_2)}{w_1 + w_2}, \qquad v_2 = u_2 + w_2 \frac{2(u_1 - u_2)}{w_1 + w_2}$$
- Event-driven $O(N)$ scheduling: Because 1D hard spheres cannot overtake one another, left-to-right order is invariant; scanning only adjacent pairs finds the next exact collision time and prevents tunnelling. Diagnostic samples are recorded at fixed intervals `sample_dt` up to each collision (within a `1e-12` tolerance) before jumping to the exact collision time.

## Results

![1D hard-sphere diagnostics](figures/collision_diagnostics.png)

## Notes

- Maximum absolute kinetic energy drift $|E - E_0|$ stays below `2.1e-15` across the 5-particle run ($E_0 = 10.5425$), while the inner particles exchange momentum with the fixed walls.
- Rescaling to $(q_1, q_2) = (\sqrt{3}\,x_1, x_2)$ maps the `3:1` system onto a billiard inside a $(30^\circ, 60^\circ, 90^\circ)$ right triangle. Its reflection group is the finite dihedral group $D_{12}$, restricting the velocity scatter plot to at most 12 discrete points along the constant-KE ellipse $3v_1^2 + v_2^2 = 2E_0$.
