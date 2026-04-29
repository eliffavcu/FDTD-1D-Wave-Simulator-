"""
1D FDTD Electromagnetic Wave Solver using the Yee Lattice and Leapfrog Algorithm.

Key improvements in this version:
- Correct periodic boundary handling by storing H on a full ring of NX values
  (so the last H couples E[-1] and E[0]).
- Adds proper "18.8 initial sine over full domain" initialization.
- Improves "open" boundary using 1st-order Mur absorbing boundary (simple ABC).
"""

import numpy as np
from typing import Literal, List, Tuple


class FDTDSolver1D:
    """
    1D FDTD solver for electromagnetic wave propagation (normalized units: c=1).

    We store:
      - E on integer grid points: E[0..NX-1]
      - H on staggered half-steps. For periodic correctness, we store H[0..NX-1]
        where H[i] sits between E[i] and E[(i+1) mod NX] (ring).

    Update equations (classic 1D, c=1):
        H^{n+1/2}[i] = H^{n-1/2}[i] - S * (E^n[i+1] - E^n[i])
        E^{n+1}[i]   = E^n[i]       - S_e[i] * (H^{n+1/2}[i] - H^{n+1/2}[i-1])

    where:
      S = dt/dx (Courant number, must be <= 1 for stability),
      S_e[i] = S / eps_r[i] models dielectrics (eps_r = n^2, mu_r=1).
    """

    def __init__(
        self,
        nx: int,
        courant_s: float,
        boundary: Literal["periodic", "hard", "open"] = "periodic"
    ):
        self.nx = nx
        self.S = float(courant_s)
        self.boundary = boundary

        # Fields
        self.E = np.zeros(nx, dtype=float)
        # Full ring storage for H so periodic is physically consistent
        self.H = np.zeros(nx, dtype=float)

        # E-update coefficient (spatially varying for dielectrics)
        self.S_e = np.full(nx, self.S, dtype=float)

        self.time_step = 0

        # For Mur open boundary (needs previous boundary values)
        self._prev_E0 = 0.0
        self._prev_E1 = 0.0
        self._prev_EN2 = 0.0
        self._prev_EN1 = 0.0

        self.E_history: List[np.ndarray] = []
        self.H_history: List[np.ndarray] = []

    # -----------------------------
    # Initial conditions
    # -----------------------------
    def set_initial_sine(
        self,
        amplitude: float,
        wavelength: float,
        phase: float = 0.0,
        set_H_in_phase: bool = True
    ) -> None:
        """
        Set the 18.8-style initial conditions across the full domain:
            E(z,0) = A sin(2π z / λ + phase)
            H(z,0) = A sin(2π z / λ + phase)  (optionally, with half-cell stagger)

        Because H is staggered in space (half-step), we use positions (i+0.5)
        for H when set_H_in_phase is True.

        Args:
            amplitude: A
            wavelength: λ (in grid units)
            phase: phase offset
            set_H_in_phase:
                True  -> H uses staggered positions (i+0.5), matching Yee lattice
                False -> H uses same positions as E (less consistent, but simpler)
        """
        i = np.arange(self.nx, dtype=float)
        self.E[:] = amplitude * np.sin(2.0 * np.pi * i / wavelength + phase)

        if set_H_in_phase:
            # H between E[i] and E[i+1] at position i+0.5 (periodic ring)
            self.H[:] = amplitude * np.sin(2.0 * np.pi * (i + 0.5) / wavelength + phase)
        else:
            self.H[:] = amplitude * np.sin(2.0 * np.pi * i / wavelength + phase)

    # -----------------------------
    # Materials
    # -----------------------------
    def set_dielectric_region(self, start: int, end: int, refractive_index: float) -> None:
        """
        Dielectric region:
          eps_r = n^2  (mu_r = 1)
          S_e = S / eps_r
        """
        eps_r = refractive_index ** 2
        self.S_e[start:end] = self.S / eps_r

    # -----------------------------
    # Sources
    # -----------------------------
    @staticmethod
    def gaussian_pulse(t: float, width: float, delay: float) -> float:
        return np.exp(-((t - delay) ** 2) / (width ** 2))

    @staticmethod
    def sinusoidal_source(t: float, frequency: float) -> float:
        return np.sin(2 * np.pi * frequency * t)

    def inject_source(self, position: int, amplitude: float, method: Literal["hard", "soft"] = "soft") -> None:
        if method == "hard":
            self.E[position] = amplitude
        else:
            self.E[position] += amplitude

    # -----------------------------
    # Updates
    # -----------------------------
    def update_H(self) -> None:
        """
        H[i] is between E[i] and E[i+1] (ring for periodic).
        Vector form using roll:
            dE = E[i+1] - E[i]  => roll(E,-1) - E
        """
        dE = np.roll(self.E, -1) - self.E
        self.H[:] = self.H[:] - self.S * dE

        if self.boundary != "periodic":
            # For non-periodic domains, H at the last ring element is not physical;
            # we can pin it to 0 to avoid unintended coupling across ends.
            self.H[-1] = 0.0

    def update_E(self) -> None:
        """
        E update uses curl of H:
            E[i] = E[i] - S_e[i] * (H[i] - H[i-1])
        """
        if self.boundary == "periodic":
            dH = self.H - np.roll(self.H, 1)
            self.E[:] = self.E[:] - self.S_e[:] * dH
        else:
            # interior only
            dH = self.H[1:self.nx - 1] - self.H[0:self.nx - 2]
            self.E[1:self.nx - 1] = self.E[1:self.nx - 1] - self.S_e[1:self.nx - 1] * dH

    def apply_boundary_conditions(self) -> None:
        if self.boundary == "periodic":
            # Nothing extra needed (ring update already enforces periodicity)
            return

        if self.boundary == "hard":
            self.E[0] = 0.0
            self.E[-1] = 0.0
            return

        if self.boundary == "open":
            # 1st-order Mur absorbing boundary (simple ABC)
            # E(0,n+1)  = E(1,n)  + coef*(E(1,n+1)  - E(0,n))
            # E(N-1,n+1)= E(N-2,n)+ coef*(E(N-2,n+1)- E(N-1,n))
            coef = (self.S - 1.0) / (self.S + 1.0)

            E0_new = self._prev_E1 + coef * (self.E[1] - self._prev_E0)
            EN1_new = self._prev_EN2 + coef * (self.E[-2] - self._prev_EN1)

            self.E[0] = E0_new
            self.E[-1] = EN1_new

    def step(self) -> None:
        # Store previous boundary values for Mur open boundary
        self._prev_E0 = float(self.E[0])
        self._prev_E1 = float(self.E[1])
        self._prev_EN2 = float(self.E[-2])
        self._prev_EN1 = float(self.E[-1])

        self.update_H()
        self.update_E()
        self.apply_boundary_conditions()
        self.time_step += 1

    def run(
        self,
        nt: int,
        source_position: int = None,
        source_type: Literal["gaussian", "sine"] = "gaussian",
        pulse_width: float = 20.0,
        pulse_delay: float = 40.0,
        frequency: float = 0.05,
        record_interval: int = 1
    ) -> Tuple[List[np.ndarray], List[np.ndarray]]:

        self.E_history = []
        self.H_history = []

        for t in range(nt):
            if source_position is not None:
                if source_type == "gaussian":
                    amplitude = self.gaussian_pulse(t, pulse_width, pulse_delay)
                else:
                    amplitude = self.sinusoidal_source(t, frequency)
                self.inject_source(source_position, amplitude, method="soft")

            self.step()

            if t % record_interval == 0:
                self.E_history.append(self.E.copy())
                self.H_history.append(self.H.copy())

        return self.E_history, self.H_history

    def reset(self) -> None:
        self.E[:] = 0.0
        self.H[:] = 0.0
        self.time_step = 0
        self.E_history = []
        self.H_history = []
