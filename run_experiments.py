"""
FDTD Electromagnetic Wave Simulation - Experiment Runner

Now includes:
- Scenario 0: Book problem 18.8 initial sine E and H over entire domain
- Scenario A-D remain (source-driven cases)
"""

import numpy as np
import matplotlib.pyplot as plt
import os

from fdtd_solver import FDTDSolver1D
import config

OUTPUT_DIR = "figures"
os.makedirs(OUTPUT_DIR, exist_ok=True)


def plot_snapshots(E_history, times, title, filename, dielectric_region=None, ylim=None):
    n_panels = len(times)
    fig, axes = plt.subplots(n_panels, 1, figsize=(10, 2.5 * n_panels))

    if n_panels == 1:
        axes = [axes]

    x = np.arange(len(E_history[0]))

    for ax, t_idx in zip(axes, times):
        ax.plot(x, E_history[t_idx], linewidth=1.5, label="E field")
        ax.axhline(y=0, linestyle="--", linewidth=0.5)

        if dielectric_region is not None:
            start, end = dielectric_region
            ax.axvspan(start, end, alpha=0.2, label=f"Dielectric (n={config.REFRACTIVE_INDEX})")

        ax.set_ylabel("E amplitude")
        ax.set_title(f"snapshot index = {t_idx}  (t ≈ {t_idx * config.PLOT_INTERVAL})")

        if ylim:
            ax.set_ylim(ylim)

        ax.legend(loc="upper right")
        ax.grid(True, alpha=0.3)

    axes[-1].set_xlabel("Position (grid index)")
    fig.suptitle(title, fontsize=14, fontweight="bold")
    plt.tight_layout()
    plt.savefig(os.path.join(OUTPUT_DIR, f"{filename}.png"), dpi=150)
    plt.close()
    print(f"  Saved: {filename}.png")


# ==========================================================
# Scenario 0 (BOOK 18.8): Initial sine across full domain
# ==========================================================
def scenario_0_initial_sine_188():
    print("\n" + "=" * 60)
    print("SCENARIO 0 (18.8): Initial Sine E and H over Entire Domain (Periodic BC)")
    print("=" * 60)

    solver = FDTDSolver1D(
        nx=config.NX,
        courant_s=config.COURANT_S,
        boundary="periodic"
    )

    # Set initial conditions exactly in spirit of 18.8:
    # E(z,0)=0.1 sin(2π z/100), H(z,0)=0.1 sin(2π z/100)
    solver.set_initial_sine(
        amplitude=config.INITIAL_SINE_AMPLITUDE,
        wavelength=config.INITIAL_SINE_WAVELENGTH,
        phase=0.0,
        set_H_in_phase=True  # Yee-consistent staggering
    )

    # Run WITHOUT injecting a source (pure evolution from initial conditions)
    E_history, _ = solver.run(
        nt=config.NT,
        source_position=None,
        record_interval=config.PLOT_INTERVAL
    )

    times = [0, 20, 40, 80]
    plot_snapshots(
        E_history, times,
        title="Scenario 0 (18.8): Evolution from Initial Sinusoidal Fields (Periodic BC)",
        filename="scenario_0_initial_sine_188",
        ylim=config.FIELD_YLIM
    )

    print("  -> This matches the book’s 18.8 initial-condition problem.")


# ==========================================================
# Scenario A: periodic + injected Gaussian
# ==========================================================
def scenario_a_periodic_boundary():
    print("\n" + "=" * 60)
    print("SCENARIO A: Free Space Propagation (Periodic Boundary) + Gaussian Source")
    print("=" * 60)

    solver = FDTDSolver1D(
        nx=config.NX,
        courant_s=config.COURANT_S,
        boundary="periodic"
    )

    E_history, _ = solver.run(
        nt=config.NT,
        source_position=config.SOURCE_POSITION,
        source_type="gaussian",
        pulse_width=config.PULSE_WIDTH,
        pulse_delay=config.PULSE_DELAY,
        record_interval=config.PLOT_INTERVAL
    )

    times = [10, 30, 50, 70]
    plot_snapshots(
        E_history, times,
        title="Scenario A: Gaussian Pulse in Free Space (Periodic BC)",
        filename="scenario_a_periodic",
        ylim=config.FIELD_YLIM
    )


# ==========================================================
# Scenario B: hard boundary
# ==========================================================
def scenario_b_hard_boundary():
    print("\n" + "=" * 60)
    print("SCENARIO B: Reflection from Hard Boundary (E=0)")
    print("=" * 60)

    solver = FDTDSolver1D(
        nx=config.NX,
        courant_s=config.COURANT_S,
        boundary="hard"
    )

    source_pos = 60

    E_history, _ = solver.run(
        nt=config.NT,
        source_position=source_pos,
        source_type="gaussian",
        pulse_width=config.PULSE_WIDTH,
        pulse_delay=config.PULSE_DELAY,
        record_interval=config.PLOT_INTERVAL
    )

    times = [15, 40, 55, 75]
    plot_snapshots(
        E_history, times,
        title="Scenario B: Reflection from Hard Boundary (E=0)",
        filename="scenario_b_hard_boundary",
        ylim=config.FIELD_YLIM
    )


# ==========================================================
# Scenario C: dielectric interface (open boundaries)
# ==========================================================
def scenario_c_dielectric_medium():
    print("\n" + "=" * 60)
    print("SCENARIO C: Dielectric Interface (Transmission & Reflection)")
    print("=" * 60)

    solver = FDTDSolver1D(
        nx=config.NX,
        courant_s=config.COURANT_S,
        boundary="open"
    )

    solver.set_dielectric_region(
        start=config.DIELECTRIC_START,
        end=config.DIELECTRIC_END,
        refractive_index=config.REFRACTIVE_INDEX
    )

    n1, n2 = 1.0, config.REFRACTIVE_INDEX
    r_theory = (n1 - n2) / (n1 + n2)
    R_theory = r_theory ** 2

    print(f"  Dielectric region: [{config.DIELECTRIC_START}, {config.DIELECTRIC_END}]")
    print(f"  Refractive index: n = {config.REFRACTIVE_INDEX}")
    print(f"  Theoretical r = {r_theory:.3f},  R = {R_theory:.1%}")

    E_history, _ = solver.run(
        nt=config.NT,
        source_position=config.SOURCE_POSITION,
        source_type="gaussian",
        pulse_width=config.PULSE_WIDTH,
        pulse_delay=config.PULSE_DELAY,
        record_interval=config.PLOT_INTERVAL
    )

    times = [20, 35, 50, 70]
    plot_snapshots(
        E_history, times,
        title=f"Scenario C: Dielectric Interface (n={config.REFRACTIVE_INDEX})",
        filename="scenario_c_dielectric",
        dielectric_region=(config.DIELECTRIC_START, config.DIELECTRIC_END),
        ylim=config.FIELD_YLIM
    )


# ==========================================================
# Scenario D: instability
# ==========================================================
def scenario_d_instability():
    print("\n" + "=" * 60)
    print("SCENARIO D: Numerical Instability (Courant S > 1)")
    print("=" * 60)

    unstable_s = 1.05
    print(f"  Using Courant S = {unstable_s} (stability requires S <= 1.0)")

    solver = FDTDSolver1D(
        nx=config.NX,
        courant_s=unstable_s,
        boundary="periodic"
    )

    nt_unstable = 200

    E_history, _ = solver.run(
        nt=nt_unstable,
        source_position=config.SOURCE_POSITION,
        source_type="gaussian",
        pulse_width=config.PULSE_WIDTH,
        pulse_delay=config.PULSE_DELAY,
        record_interval=config.PLOT_INTERVAL
    )

    times = [5, 15, 25, 35]
    fig, axes = plt.subplots(2, 2, figsize=(12, 8))
    axes = axes.flatten()
    x = np.arange(len(E_history[0]))

    for ax, t_idx in zip(axes, times):
        E = E_history[t_idx]
        ax.plot(x, E, linewidth=1.0)
        ax.axhline(y=0, linestyle="--", linewidth=0.5)
        ax.set_title(f"t≈{t_idx * config.PLOT_INTERVAL}, max|E|={np.max(np.abs(E)):.2e}")
        ax.grid(True, alpha=0.3)

    fig.suptitle(
        f"Scenario D: Instability (S = {unstable_s} > 1)\nFields grow exponentially",
        fontsize=12, fontweight="bold"
    )
    plt.tight_layout()
    plt.savefig(os.path.join(OUTPUT_DIR, "scenario_d_instability.png"), dpi=150)
    plt.close()
    print("  Saved: scenario_d_instability.png")

    max_E = [np.max(np.abs(E)) for E in E_history]
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.semilogy(np.arange(len(max_E)) * config.PLOT_INTERVAL, max_E, linewidth=2)
    ax.set_xlabel("Time")
    ax.set_ylabel("max|E| (log)")
    ax.set_title(f"Exponential Growth of max|E| (S={unstable_s})")
    ax.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(OUTPUT_DIR, "scenario_d_growth.png"), dpi=150)
    plt.close()
    print("  Saved: scenario_d_growth.png")


def main():
    print("\n" + "#" * 60)
    print("#  1D FDTD Electromagnetic Wave Simulation")
    print("#  Scenarios: 18.8 + A/B/C/D")
    print("#" * 60)

    print("\nSimulation Parameters:")
    print(f"  NX = {config.NX}, DX = {config.DX}")
    print(f"  NT = {config.NT}")
    print(f"  Courant S = {config.COURANT_S}")
    print(f"  Source position = {config.SOURCE_POSITION}")

    # Book problem 18.8 scenario
    scenario_0_initial_sine_188()

    # Original scenarios
    scenario_a_periodic_boundary()
    scenario_b_hard_boundary()
    scenario_c_dielectric_medium()
    scenario_d_instability()

    print("\nDone. Figures saved to:", os.path.abspath(OUTPUT_DIR))


if __name__ == "__main__":
    main()
