import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
from matplotlib.animation import FuncAnimation, PillowWriter

class InverseSquare:
    """Inverse square force"""

    def __init__(self, A = -1.0):
        #A is -GMm for gravity; Qq/(4pie_0) for EMag
        self.A = A

    def __call__(self, x, t = 0.0):
        
        r = np.linalg.norm(x)
        return self.A * x / (r ** 3)

    def potential(self, x):
        
        r = np.linalg.norm(x)
        return self.A / r


class HookeForce:
    """Hooke's law"""

    def __init__(self, k = -1.0):
        self.k = k

    def __call__(self, x, t = 0.0):
        return self.k * x

    def potential(self, x):
        return -0.5 * self.k * np.dot(x, x)


class Body:
    def __init__(self, x_0, v_0, m = 1.0, label=""):
        
        self.x = np.array(x_0, dtype = float)
        self.v = np.array(v_0, dtype = float)
        self.m = float(m)
        
        self.t = 0.0
        self.label = label

        self.x_history = [self.x.copy()]
        self.v_history = [self.v.copy()]
        self.t_history = [self.t]

    def record(self):
        
        self.x_history.append(self.x.copy())
        self.v_history.append(self.v.copy())
        self.t_history.append(self.t)

    @property
    def trajectory(self):
        return np.array(self.x_history)

    @property
    def velocities(self):
        return np.array(self.v_history)

    @property
    def times(self):
        return np.array(self.t_history)

    def energies(self, force):
        """Produces an array of Ek, Ep, Ek + Ep"""
        x_s = self.trajectory
        v_s = self.velocities
        E_k = 0.5 * self.m * np.sum(v_s ** 2, axis = 1)
        E_p = np.array([force.potential(pos) for pos in x_s])
        return E_k, E_p, E_k + E_p

    def angular_momentum(self):
        x_s = self.trajectory
        v_s = self.velocities
        return self.m * (x_s[:, 0] * v_s[:, 1] - x_s[:, 1] * v_s[:, 0])

######
    
def step_euler(body, force, dt):
    """Euler's method"""
    f = force(body.x, body.t)
    body.x += dt * body.v
    body.v += dt * (f / body.m)
    body.t += dt


def step_leapfrog(body, force, dt):
    """Leapfrog method"""
    body.x += 0.5 * dt * body.v
    body.t += 0.5 * dt
    f = force(body.x, body.t)
    body.v += dt * (f / body.m)
    body.x += 0.5 * dt * body.v
    body.t += 0.5 * dt


def simulate(bodies, force, stepper, dt, n_steps):
    """Advances simulation n steps"""
    for _ in range(n_steps):
        for body in bodies:
            stepper(body, force, dt)
            body.record()

##### Comparison
            
def run_part1():
    
    force = InverseSquare(A = -1.0)
    x_0 = [1.5, 2.0]
    v_0 = [0.4, 0.0]

    dt = 0.04
    t_max = 50.0  # 4 full orbits
    n_steps = int(t_max / dt)

    euler_body = Body(x_0, v_0, m = 1.0, label = "Euler")
    leapfrog_body = Body(x_0, v_0, m = 1.0, label = "Leapfrog")

    simulate([euler_body], force, step_euler, dt, n_steps)
    simulate([leapfrog_body], force, step_leapfrog, dt, n_steps)

    fig, axes = plt.subplots(2, 2, figsize = (12, 9))
    ax_traj, ax_etot = axes[0, 0], axes[0, 1]
    ax_kepe, ax_ang = axes[1, 0], axes[1, 1]

    #Trajectories
    ax_traj.plot(0, 0, "yo", markersize=11, markeredgecolor="k", label="Sun (0, 0)")
    ax_traj.plot(x_0[0], x_0[1], "ko", markersize=5, label="Start (1.5, 2)")
    for b, style in [(euler_body, "--"), (leapfrog_body, "-")]:
        tr = b.trajectory
        ax_traj.plot(tr[:, 0], tr[:, 1], style, label=b.label)
        
    ax_traj.set_title(f"Trajectories (dt = {dt})")
    ax_traj.set_xlabel("$x_1$")
    ax_traj.set_ylabel("$x_2$")
    
    ax_traj.axis("equal")
    ax_traj.legend()
    ax_traj.grid(True, alpha=0.25)

    #Total Energy
    for b, style in [(euler_body, "--"), (leapfrog_body, "-")]:
        _, _, E = b.energies(force)
        ax_etot.plot(b.times, E, style, label=f"{b.label} Total E")
        
    ax_etot.set_title("Total Energy $E = T + V$")
    ax_etot.set_xlabel("Time $t$")
    ax_etot.set_ylabel("Energy")
    
    ax_etot.legend()
    ax_etot.grid(True, alpha=0.25)

    # 3. Kinetic & Potential Energies
    Ek_lf, Ep_lf, _ = leapfrog_body.energies(force)
    Ek_eu, Ep_eu, _ = euler_body.energies(force)
    
    ax_kepe.plot(leapfrog_body.times, Ek_lf, "C1-", label="Leapfrog Kinetic $T$")
    ax_kepe.plot(leapfrog_body.times, Ep_lf, "C0-", label="Leapfrog Potential $V$")
    ax_kepe.plot(euler_body.times, Ek_eu, "C1--", alpha=0.6, label="Euler Kinetic $T$")
    ax_kepe.plot(euler_body.times, Ep_eu, "C0--", alpha=0.6, label="Euler Potential $V$")
    
    ax_kepe.set_title("Kinetic & Potential Energy Exchange")
    ax_kepe.set_xlabel("Time $t$")
    ax_kepe.set_ylabel("Energy")
    
    ax_kepe.legend(fontsize=8)
    ax_kepe.grid(True, alpha=0.25)

    #Angular Momentum
    for b, style in [(euler_body, "--"), (leapfrog_body, "-")]:
        L = b.angular_momentum()
        ax_ang.plot(b.times, L, style, label = b.label)
        
    ax_ang.set_title("Angular Momentum")
    ax_ang.set_xlabel("Time $t$")
    ax_ang.set_ylabel("$L_z$")
    
    ax_ang.legend()
    ax_ang.grid(True, alpha = 0.25)

    plt.tight_layout()
    plt.show()

def run_part2():
    force = InverseSquare(A=-1.0)
    x_0 = np.array([1.5, 2.0])
    speed0 = 0.4  # Same initial position & speed

    angles_deg = np.linspace(-65, 25, 12)
    bodies = []
    
    for deg in angles_deg:
        rad = np.radians(deg)
        v_0 = speed0 * np.array([np.cos(rad), np.sin(rad)])
        bodies.append(Body(x_0, v_0, m=1.0, label=f"{deg:+.0f}°"))

    dt = 0.01
    t_max = 26.0  #2 full periods
    n_steps = int(t_max / dt)
    simulate(bodies, force, step_leapfrog, dt, n_steps)

    trajs = [b.trajectory for b in bodies]
    times = bodies[0].times

    fig, ax = plt.subplots(figsize=(8, 8))
    ax.plot(0, 0, "yo", markersize=13, markeredgecolor="k", zorder=5, label="Sun (0, 0)")
    ax.plot(x_0[0], x_0[1], "k*", markersize=12, zorder=6, label="Start / Refocus Point")


    all_pts = np.vstack(trajs)
    pad = 0.3
    ax.set_xlim(all_pts[:, 0].min() - pad, all_pts[:, 0].max() + pad)
    ax.set_ylim(all_pts[:, 1].min() - pad, all_pts[:, 1].max() + pad)
    
    ax.set_aspect("equal")
    ax.set_xlabel("$x_1$")
    ax.set_ylabel("$x_2$")
    
    ax.grid(True, alpha=0.25)

    cmap = plt.cm.viridis(np.linspace(0.05, 0.95, len(bodies)))
    lines, dots = [], []
    for i, b in enumerate(bodies):
        (line,) = ax.plot([], [], color=cmap[i], lw=1.3, alpha=0.85, label=b.label)
        (dot,) = ax.plot([], [], "o", color=cmap[i], markersize=5)
        lines.append(line)
        dots.append(dot)

    time_text = ax.text(0.03, 0.95, "", transform=ax.transAxes, fontsize=11)
    ax.set_title("Equal-Energy Trajectories with Varying Velocity Directions")
    ax.legend(loc="lower left", ncol=2, fontsize=8)

    stride = 8
    frames = range(0, len(times), stride)

    def update(frame_idx):
        for i, tr in enumerate(trajs):
            lines[i].set_data(tr[: frame_idx + 1, 0], tr[: frame_idx + 1, 1])
            dots[i].set_data([tr[frame_idx, 0]], [tr[frame_idx, 1]])
        time_text.set_text(f"t = {times[frame_idx]:.2f}  (Period T ≈ 12.27)")
        return lines + dots + [time_text]

    anim = FuncAnimation(fig, update, frames=frames, interval=20, blit=False)

    out_dir = Path(__file__).resolve().parent / "figures"
    out_dir.mkdir(parents=True, exist_ok=True)
    anim.save(out_dir / "equal_energy_ensemble.gif", writer=PillowWriter(fps=25), dpi=90)

    plt.tight_layout()
    plt.show()


if __name__ == "__main__":
    run_part1()
    run_part2()