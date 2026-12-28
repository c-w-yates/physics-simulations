import numpy as np
import matplotlib.pyplot as plt


class Particle:
    """Represents a hard point particle or imovvable wall"""

    def __init__(self, position, velocity, mass=None, inv_mass=None, radius=0.0, name=""):
        self.position = float(position)
        self.velocity = float(velocity)
        self.radius = float(radius)
        self.name = name

        if inv_mass is not None:
            self.inv_mass = float(inv_mass)
        elif mass is not None and mass > 0:
            self.inv_mass = 1.0 / float(mass)
        else:
            raise ValueError("Give +ve or inv mass")

    @property
    def mass(self):
        return np.inf if self.inv_mass == 0.0 else 1.0 / self.inv_mass

    @property
    def momentum(self):
        return 0.0 if self.inv_mass == 0.0 else self.velocity / self.inv_mass

    @property
    def kinetic_energy(self):
        return 0.0 if self.inv_mass == 0.0 else 0.5 * (self.velocity ** 2) / self.inv_mass


def collide(p1, p2):
    """
    Simulates collision
    """
    u1, u2 = p1.velocity, p2.velocity
    w1, w2 = p1.inv_mass, p2.inv_mass


    if w1 + w2 == 0.0:
        return


    impulse_factor = 2.0 * (u1 - u2) / (w1 + w2)
    p1.velocity = u1 - w1 * impulse_factor
    p2.velocity = u2 + w2 * impulse_factor


def time_to_collision(p1, p2):
    """
    Returns time until colln.
    """
    rel_vel = p1.velocity - p2.velocity 
    if rel_vel <= 0.0:
        return np.inf

    gap = (p2.position - p2.radius) - (p1.position + p1.radius)
    if gap < -1e-12:
        raise RuntimeError(f"Overlap detected between {p1.name} and {p2.name}: gap={gap}")

    return max(0.0, gap) / rel_vel


def leapForward(particles, dt):
    """Ticks position forward dt"""
    for p in particles:
        p.position += p.velocity * dt


def showState(t, particles):
    """Prints time, posn, vel, Ek"""
    total_ke = sum(p.kinetic_energy for p in particles)
    pos_str = ", ".join(f"{p.name}:{p.position:6.3f}" for p in particles[1:-1])
    vel_str = ", ".join(f"{p.name}:{p.velocity:6.3f}" for p in particles[1:-1])
    print(f"t={t:6.2f} | Pos=[{pos_str}] | Vel=[{vel_str}] | KE={total_ke:.6f}")


def run_simulation(particles, t_max, sample_dt, verbose=False):
    """
    1. Next collision time for pairs
    2. Steps forward intervals to record states for plotting.
    3. Jumps to exact collision time and calls collide().
    """
    t = 0.0
    next_sample_t = 0.0

    times = []
    positions_history = {p.name: [] for p in particles[1:-1]}
    velocities_history = {p.name: [] for p in particles[1:-1]}
    ke_history = []
    mom_history = []

    def record_state(current_t):
        times.append(current_t)
        for p in particles[1:-1]:
            positions_history[p.name].append(p.position)
            velocities_history[p.name].append(p.velocity)
        ke_history.append(sum(p.kinetic_energy for p in particles))
        mom_history.append(sum(p.momentum for p in particles))
        if verbose:
            showState(current_t, particles)

    record_state(t)
    next_sample_t += sample_dt

    collision_count = 0
    while t < t_max:
        min_dt = np.inf
        colliding_pair = None
        for i in range(len(particles) - 1):
            dt_col = time_to_collision(particles[i], particles[i + 1])
            if dt_col < min_dt:
                min_dt = dt_col
                colliding_pair = (particles[i], particles[i + 1])

        t_next_col = t + min_dt

        while next_sample_t <= min(t_next_col, t_max) + 1e-12:
            step = next_sample_t - t
            if step > 0:
                leapForward(particles, step)
                t = next_sample_t
            record_state(t)
            next_sample_t += sample_dt

        if t_next_col > t_max:
            leapForward(particles, t_max - t)
            t = t_max
            break

        remaining_to_col = t_next_col - t
        if remaining_to_col > 0:
            leapForward(particles, remaining_to_col)
            t = t_next_col

        collide(colliding_pair[0], colliding_pair[1])
        collision_count += 1

    return (
        np.array(times),
        positions_history,
        velocities_history,
        np.array(ke_history),
        np.array(mom_history),
        collision_count,
    )


def build_box_system(box_length, specs):
    """
    Creates a 1D box [0, box_length] bounded by two walls (inv_mass=0),
    containing particles sorted from left to right.
    specs: list of (name, position, velocity, mass, radius)
    """
    left_wall = Particle(position=0.0, velocity=0.0, inv_mass=0.0, radius=0.0, name="LeftWall")
    right_wall = Particle(position=box_length, velocity=0.0, inv_mass=0.0, radius=0.0, name="RightWall")
    inner = [
        Particle(position=pos, velocity=vel, mass=m, radius=r, name=name)
        for (name, pos, vel, m, r) in specs
    ]
    return [left_wall] + inner + [right_wall]


# PROBLEM 2

if __name__ == "__main__":
    print("Two Equal Masses")
    sys_equal = build_box_system(
        box_length=5.0,
        specs=[
            ("P1", 1.5, 1.2, 1.0, 0.1),
            ("P2", 3.5, -0.8, 1.0, 0.1),
        ],
    )
    t_eq, pos_eq, vel_eq, ke_eq, mom_eq, n_col_eq = run_simulation(
        sys_equal, t_max=10.0, sample_dt=0.5, verbose=True
    )
    print(f"Total collisions: {n_col_eq} | Max KE drift: {np.max(np.abs(ke_eq - ke_eq[0])):.2e}\n")

    print("Two Unequal Masses")
    sys_unequal = build_box_system(
        box_length=5.0,
        specs=[
            ("P1", 1.5, 1.0, 3.0, 0.1),
            ("P2", 3.5, -1.5, 1.0, 0.1),
        ],
    )
    t_un, pos_un, vel_un, ke_un, mom_un, n_col_un = run_simulation(
        sys_unequal, t_max=20.0, sample_dt=0.05, verbose=False
    )
    print(f"Total collisions: {n_col_un} | Max KE drift: {np.max(np.abs(ke_un - ke_un[0])):.2e}\n")

    print("Five Unequal Masses")
    sys_multi = build_box_system(
        box_length=10.0,
        specs=[
            ("P1", 1.0, 2.0, 1.0, 0.1),
            ("P2", 3.0, -1.5, 2.5, 0.1),
            ("P3", 5.0, 0.8, 5.0, 0.1),
            ("P4", 7.0, -2.2, 1.5, 0.1),
            ("P5", 9.0, -0.5, 4.0, 0.1),
        ],
    )
    t_m, pos_m, vel_m, ke_m, mom_m, n_col_m = run_simulation(
        sys_multi, t_max=30.0, sample_dt=0.05, verbose=False
    )
    print(f"Total collisions: {n_col_m} | Max KE drift: {np.max(np.abs(ke_m - ke_m[0])):.2e}")

    fig, axes = plt.subplots(2, 2, figsize=(12, 9))

    #Trajectories for unequal
    axes[0, 0].plot(t_un, pos_un["P1"], label="P1 (m=3)")
    axes[0, 0].plot(t_un, pos_un["P2"], label="P2 (m=1)")
    axes[0, 0].set_title("Unequal Masses: Trajectories x(t)")
    axes[0, 0].set_xlabel("Time")
    axes[0, 0].set_ylabel("Position")
    axes[0, 0].legend()
    axes[0, 0].grid(True)

    #Scatter plot of positions
    axes[0, 1].scatter(pos_un["P1"], pos_un["P2"], s=12, alpha=0.7, c=t_un, cmap="viridis")
    axes[0, 1].set_title("Scatter Plot of Positions (x1 vs x2)")
    axes[0, 1].set_xlabel("Position P1 (m=3)")
    axes[0, 1].set_ylabel("Position P2 (m=1)")
    axes[0, 1].grid(True)

    #Scatter plot of velocities
    axes[1, 0].scatter(vel_un["P1"], vel_un["P2"], s=15, alpha=0.8, color="crimson")
    axes[1, 0].set_title("Scatter Plot of Velocities (v1 vs v2)")
    axes[1, 0].set_xlabel("Velocity P1 (m=3)")
    axes[1, 0].set_ylabel("Velocity P2 (m=1)")
    axes[1, 0].grid(True)

    #Ek conservation
    axes[1, 1].plot(t_m, ke_m, color="darkgreen", label="Total KE (5 particles)")
    axes[1, 1].set_ylim(ke_m[0] * 0.95, ke_m[0] * 1.05)
    axes[1, 1].set_title("Total Kinetic Energy Conservation (5 Unequal Masses)")
    axes[1, 1].set_xlabel("Time")
    axes[1, 1].set_ylabel("Total Kinetic Energy")
    axes[1, 1].legend()
    axes[1, 1].grid(True)

    plt.tight_layout()
    plt.savefig("session6_problem2_diagnostics.png", dpi=150)
    plt.show()