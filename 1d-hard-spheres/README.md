# 1D Elastic Hard-Sphere Simulation

Event-driven 1D elastic collision engine in Python verifying kinetic energy conservation and exploring phase-space structure across equal- and unequal-mass systems.

## Method

- **Inverse-mass impulse formulation:** Every `Particle` stores $w_i = 1/m_i$, unifying particle–particle collisions and immovable walls ($w = 0$) in one branchless update without $\infty/\infty$ singularities:
  $$v_1 = u_1 - w_1 \frac{2(u_1 - u_2)}{w_1 + w_2}, \qquad v_2 = u_2 + w_2 \frac{2(u_1 - u_2)}{w_1 + w_2}$$
- **Event-driven $O(N)$ scheduling:** Because 1D hard spheres cannot overtake one another, left-to-right order is invariant; scanning only adjacent pairs finds the next exact collision time and prevents tunnelling. Diagnostic samples are clamped to collision timestamps to eliminate cumulative float drift.

## Results

![1D hard-sphere diagnostics](figures/collision_diagnostics.png)

## Key Takeaways

- **Machine-precision conservation:** Relative total kinetic energy drift stays at the floating-point floor across the 5-particle run (while total inner-particle momentum exchanges impulses with the fixed walls).
- **Discrete 3:1 billiard symmetry:** Rescaling to $(q_1, q_2) = (\sqrt{3}\,x_1, x_2)$ maps the `3:1` system onto a billiard inside a $(30^\circ, 60^\circ, 90^\circ)$ right triangle. Its reflection group is the finite dihedral group $D_6$ (order 12), restricting the velocity scatter plot to at most 12 discrete points along the constant-KE ellipse $3v_1^2 + v_2^2 = 2E_0$.

## Run

```bash
python hard_spheres.py
```

Prints collision counts and maximum relative KE drift for three test cases (two equal masses, two unequal masses in a `3:1` ratio, and five unequal masses) and writes `figures/collision_diagnostics.png`.